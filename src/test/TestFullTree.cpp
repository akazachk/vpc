/**
 * @file TestFullTree.cpp
 * @brief Tests of saving the partial branch-and-bound tree as a full binary tree (-F 1, --save_full_tree)
 *
 * Several tests are ported from spkelle2/vpc (test/TestVPCEventHandler.cpp, by Shannon Kelley):
 * the terms saved for p0033 and bm23 (the same terms as there), the integration test (same cuts with and without
 * the full tree), and the test that no term changes the bound of a continuous variable (dcmulti instead of dcmulti_7).
 * Instances are read from data/instances/original/miplib2 (see TestUtility.hpp).
 *
 * The invariant tests check, for several instances and numbers of terms, that
 *   - the terms are the leaves of a full binary tree (isFullBinaryTree), with consistent counts and types,
 *   - every cut is valid on every term (checkCutsOnDisjunction, from CutValidity.hpp),
 *   - the disjunctive lower bound is at most the IP optimum (from data/ip_obj.csv),
 *   - an optimal solution of the MILP is in exactly one term, and no cut removes it.
 */
#include <algorithm> // count
#include <cmath> // abs
#include <limits>
#include <memory> // unique_ptr
#include <string>
#include <vector>

#include "catch.hpp"
#include "TestUtility.hpp"

#include <OsiCuts.hpp>
#include <OsiSolverInterface.hpp>
#ifdef USE_CBC
#include <CbcModel.hpp>
#endif

#include "CglVPC.hpp"
#include "CutValidity.hpp"
#include "Disjunction.hpp"
#include "DisjunctionUtility.hpp" // addVarBound, checkBounds, integerBoundValue, isFullBinaryTree
#include "PartialBBDisjunction.hpp"
#include "SolverHelper.hpp" // initializeSolver, checkSolverOptimality
#include "VPCError.hpp"
#include "VPCParameters.hpp"
#include "utility.hpp" // isVal

using namespace VPCParametersNamespace;

namespace {

/// Read \p instance (in data/instances/original/miplib2) and solve its LP relaxation
std::unique_ptr<OsiSolverInterface> readInstance(const std::string& instance) {
  OsiSolverInterface* solver = nullptr;
  initializeSolver(solver, requireInstance(instance), 0, 60., NULL);
  REQUIRE(solver != nullptr);
  std::unique_ptr<OsiSolverInterface> out(solver);
  out->initialSolve();
  REQUIRE(checkSolverOptimality(out.get(), false));
  return out;
} /* readInstance */

/// Parameters for a partial branch-and-bound disjunction with \p num_terms terms, saving the full tree if \p full
VPCParameters treeParams(const int num_terms, const bool full) {
  VPCParameters params;
  params.set(intParam::DISJ_TERMS, num_terms);
  params.set(intParam::MODE, 0); // partial branch-and-bound tree
  params.set(intParam::PARTIAL_BB_KEEP_PRUNED_NODES, full ? 1 : 0);
  return params;
} /* treeParams */

/// A term with the given decisions (bound 0: lower, 1: upper)
DisjunctiveTerm makeTerm(const std::vector<int>& var, const std::vector<int>& bound, const std::vector<double>& value) {
  DisjunctiveTerm term;
  term.changed_var = var;
  term.changed_bound = bound;
  term.changed_value = value;
  return term;
} /* makeTerm */

/// Whether \p sol satisfies every bound change of \p term and of the common changes of \p disj
bool solutionInTerm(const Disjunction* const disj, const DisjunctiveTerm& term, const std::vector<double>& sol) {
  const double eps = 1e-6;
  auto holds = [&](const int col, const int bound, const double val) {
    return (bound <= 0) ? (sol[col] >= val - eps) : (sol[col] <= val + eps);
  };
  for (int i = 0; i < (int) disj->common_changed_var.size(); i++) {
    if (!holds(disj->common_changed_var[i], disj->common_changed_bound[i], disj->common_changed_value[i])) {
      return false;
    }
  }
  for (int i = 0; i < (int) term.changed_var.size(); i++) {
    if (!holds(term.changed_var[i], term.changed_bound[i], term.changed_value[i])) {
      return false;
    }
  }
  return true;
} /* solutionInTerm */

#ifdef USE_CBC
/// Solve the MILP with Cbc; returns an optimal solution
std::vector<double> solveMILP(const OsiSolverInterface* const solver, double& obj) {
  std::unique_ptr<OsiSolverInterface> copy(solver->clone());
  CbcModel model(*copy);
  model.setLogLevel(0);
  model.messageHandler()->setLogLevel(0);
  model.solver()->messageHandler()->setLogLevel(0);
  model.branchAndBound();
  REQUIRE(model.isProvenOptimal());
  REQUIRE(model.bestSolution() != nullptr);
  obj = model.getObjValue();
  return std::vector<double>(model.bestSolution(), model.bestSolution() + solver->getNumCols());
} /* solveMILP */
#endif

/// Check the fields of a disjunction saved as a full tree: counts, types, and that it is a full binary tree
void requireFullTreeFields(const PartialBBDisjunction* const disj) {
  REQUIRE(disj != nullptr);
  CHECK(disj->built_as_full_tree);
  CHECK(disj->num_terms == (int) disj->terms.size());
  CHECK(disj->common_changed_var.empty());
  CHECK(disj->common_changed_bound.empty());
  CHECK(disj->common_changed_value.empty());
  CHECK(disj->common_ineqs.empty());
  std::string reason;
  CHECK(isFullBinaryTree(disj->terms, &reason));
  INFO(reason);
  CHECK(disj->isFullBinaryTree(false));

  int num_infeasible = 0, num_not_leaf = 0, num_leaf = 0;
  for (const DisjunctiveTerm& term : disj->terms) {
    CHECK((term.type == "leaf" || term.type == "pruned" || term.type == "complement"));
    num_infeasible += !term.is_feasible;
    num_not_leaf += (term.type != "leaf");
    num_leaf += (term.type == "leaf");
    CHECK(term.basis != nullptr);
    CHECK(!term.name.empty());
    CHECK(term.changed_var.size() == term.changed_bound.size());
    CHECK(term.changed_var.size() == term.changed_value.size());
    if (term.is_feasible) {
      CHECK(term.obj < std::numeric_limits<double>::max());
    }
  }
  CHECK(num_infeasible == disj->num_infeasible_terms);
  CHECK(num_not_leaf == disj->num_pruned_terms);
  CHECK(num_leaf >= 1);
} /* requireFullTreeFields */

/**
 * Generate one round of VPCs on \p instance from the full tree with \p num_terms terms and check the invariants
 * (see the file description). \p ip_obj is the IP optimum from data/ip_obj.csv.
 */
void requireFullTreeInvariants(const std::string& instance, const int num_terms, const double ip_obj) {
  std::unique_ptr<OsiSolverInterface> solver = readInstance(instance);
  const VPCParameters params = treeParams(num_terms, true);
  CglVPC gen(params, 0);
  OsiCuts cuts;
  REQUIRE_NOTHROW(gen.generateCuts(*solver, cuts));
  INFO(instance << " -d " << num_terms << " -F 1: exit reason " << CglVPC::ExitReasonName[static_cast<int>(gen.exitReason)]);
  REQUIRE(gen.disj() != nullptr);
  const PartialBBDisjunction* const disj = dynamic_cast<const PartialBBDisjunction*>(gen.disj());
  REQUIRE(disj != nullptr);
  if (disj->terms.empty()) {
    // The tree may end before it stops, e.g., with the MILP solved; then there is nothing more to check
    WARN(instance << " -d " << num_terms << " -F 1: no terms (exit reason "
        << CglVPC::ExitReasonName[static_cast<int>(gen.exitReason)] << ")");
    CHECK(gen.exitReason != CglVPC::ExitReason::SUCCESS_EXIT);
    return;
  }
  requireFullTreeFields(disj);

  // Every cut is valid on every (feasible) term
  const CutValidityResult result = checkCutsOnDisjunction(solver.get(), disj, cuts);
  INFO(result.toString());
  WARN(instance << " -d " << num_terms << " -F 1: " << disj->num_terms << " terms ("
      << disj->num_pruned_terms << " pruned or complement, " << disj->num_infeasible_terms << " infeasible), "
      << result.toString());
  CHECK(result.num_cuts == cuts.sizeRowCuts());
  CHECK(result.errors.empty());
  CHECK(result.violations.empty());
  CHECK(result.passed());
  CHECK(result.num_terms_infeasible == disj->num_infeasible_terms);

  // The disjunctive lower bound is valid
  double disj_lb = std::numeric_limits<double>::max();
  for (const DisjunctiveTerm& term : disj->terms) {
    if (term.is_feasible && term.obj < disj_lb) {
      disj_lb = term.obj;
    }
  }
  CHECK(disj_lb <= ip_obj + 1e-6 * std::max(1., std::abs(ip_obj)));
  if (gen.exitReason == CglVPC::ExitReason::SUCCESS_EXIT) {
    CHECK(disj->best_obj <= ip_obj + 1e-6 * std::max(1., std::abs(ip_obj)));
  }

#ifdef USE_CBC
  // An optimal solution of the MILP is in exactly one term (the leaves partition the integer points), and no cut removes it
  double obj = 0.;
  const std::vector<double> sol = solveMILP(solver.get(), obj);
  CHECK(obj == Approx(ip_obj).margin(1e-6 * std::max(1., std::abs(ip_obj))));
  int num_containing = 0;
  for (const DisjunctiveTerm& term : disj->terms) {
    if (solutionInTerm(disj, term, sol)) {
      num_containing++;
      CHECK(term.is_feasible);
      CHECK(term.obj <= obj + 1e-6 * std::max(1., std::abs(obj)));
    }
  }
  CHECK(num_containing == 1);
  std::vector<std::string> errors;
  const std::vector<CutViolation> sol_violations = checkCutsOnSolution(cuts, sol, errors);
  CHECK(errors.empty());
  for (const CutViolation& v : sol_violations) {
    INFO(v.toString());
    CHECK(false);
  }
#endif
} /* requireFullTreeInvariants */

} // namespace

// ------------------------- isFullBinaryTree on made-up terms -------------------------
TEST_CASE("isFullBinaryTree on made-up terms", "[full_tree]") {
  std::string reason;
  // x0 <= 0 | x0 >= 1, the latter split on x1
  const DisjunctiveTerm a = makeTerm({0}, {1}, {0.});
  const DisjunctiveTerm b = makeTerm({0, 1}, {0, 1}, {1., 0.});
  const DisjunctiveTerm c = makeTerm({0, 1}, {0, 0}, {1., 1.});

  SECTION("a full tree in any order") {
    CHECK(isFullBinaryTree({a, b, c}, &reason));
    CHECK(isFullBinaryTree({c, a, b}, &reason));
  }
  SECTION("the root alone") {
    CHECK(isFullBinaryTree({makeTerm({}, {}, {})}, &reason));
  }
  SECTION("a general integer split x <= 3 | x >= 4") {
    CHECK(isFullBinaryTree({makeTerm({2}, {1}, {3.}), makeTerm({2}, {0}, {4.})}, &reason));
  }
  SECTION("a missing leaf") {
    CHECK_FALSE(isFullBinaryTree({a, b}, &reason));
    CHECK(!reason.empty());
  }
  SECTION("not the two sides of one dichotomy") {
    CHECK_FALSE(isFullBinaryTree({makeTerm({2}, {1}, {3.}), makeTerm({2}, {0}, {5.})}, &reason));
    CHECK_FALSE(isFullBinaryTree({makeTerm({2}, {1}, {3.}), makeTerm({3}, {0}, {4.})}, &reason));
  }
  SECTION("a term and its ancestor") {
    CHECK_FALSE(isFullBinaryTree({a, b, c, makeTerm({0}, {0}, {1.})}, &reason));
  }
  SECTION("a repeated term") {
    CHECK_FALSE(isFullBinaryTree({a, b, c, c}, &reason));
  }
  SECTION("no terms") {
    CHECK_FALSE(isFullBinaryTree({}, &reason));
  }
  SECTION("decision lists of different lengths") {
    DisjunctiveTerm bad = c;
    bad.changed_value.pop_back();
    CHECK_FALSE(isFullBinaryTree({a, b, bad}, &reason));
  }
  SECTION("bound values that are not integers") {
    // x <= v | x >= v + 1 leaves out the points strictly between v and v + 1 unless v is an integer
    CHECK_FALSE(isFullBinaryTree({makeTerm({2}, {1}, {3.0000001}), makeTerm({2}, {0}, {4.0000001})}, &reason));
    CHECK(reason.find("not an integer") != std::string::npos);
    CHECK_FALSE(isFullBinaryTree({makeTerm({2}, {1}, {2.5}), makeTerm({2}, {0}, {3.5})}, &reason));
    CHECK_FALSE(isFullBinaryTree({a, makeTerm({0, 1}, {0, 1}, {1., 0.5}), makeTerm({0, 1}, {0, 0}, {1., 1.5})}, &reason));
    CHECK(isFullBinaryTree({makeTerm({2}, {1}, {-3.}), makeTerm({2}, {0}, {-2.})}, &reason));
  }
}

TEST_CASE("Bound values of integer variables are stored as exact integers", "[full_tree]") {
  SECTION("integerBoundValue") {
    CHECK(integerBoundValue(0, 3.) == 3.);
    CHECK(integerBoundValue(0, 3.0000001) == 3.);
    CHECK(integerBoundValue(1, 3.0000001) == 3.);
    CHECK(integerBoundValue(0, 2.9999999) == 3.);
    CHECK(integerBoundValue(1, 2.9999999) == 3.);
    CHECK(integerBoundValue(0, 2.5) == 3.); // x >= 2.5 is x >= 3
    CHECK(integerBoundValue(1, 2.5) == 2.); // x <= 2.5 is x <= 2
    CHECK(integerBoundValue(0, -2.5) == -2.);
    CHECK(integerBoundValue(1, -2.5) == -3.);
    CHECK(integerBoundValue(0, -1e-9) == 0.);
    CHECK(integerBoundValue(1, std::numeric_limits<double>::max()) == std::numeric_limits<double>::max());
    CHECK(integerBoundValue(0, -std::numeric_limits<double>::max()) == -std::numeric_limits<double>::max());
  }
  SECTION("addVarBound sets and records the rounded value") {
    std::unique_ptr<OsiSolverInterface> solver = readInstance("p0033.mps.gz");
    std::vector<int> var, bound;
    std::vector<double> value;
    addVarBound(solver.get(), 0, 0, 0.9999999, var, bound, value);
    addVarBound(solver.get(), 1, 1, 1e-8, var, bound, value);
    CHECK(solver->getColLower()[0] == 1.);
    CHECK(solver->getColUpper()[1] == 0.);
    REQUIRE(value.size() == 2);
    CHECK(value[0] == 1.);
    CHECK(value[1] == 0.);
    CHECK_NOTHROW(checkBounds(solver.get(), {0, 1}, {0, 1}, {0.9999999, 1e-8}));
  }
}

TEST_CASE("prepareDisjunction resets what an earlier build left", "[full_tree]") {
  // With setupAsNew not called there, a stale built_as_full_tree would let a later tree skip the check of Cbc's status
  std::unique_ptr<OsiSolverInterface> solver = readInstance("p0033.mps.gz");
  PartialBBDisjunction disj(treeParams(4, true));
  disj.prepareDisjunction(solver.get());
  REQUIRE(disj.built_as_full_tree);
  REQUIRE(disj.num_terms > 1);

  SECTION("a build that stops at once") {
    disj.params.set(intParam::DISJ_TERMS, 1);
    CHECK(disj.prepareDisjunction(solver.get()) == DisjExitReason::NO_DISJUNCTION_EXIT);
    CHECK_FALSE(disj.built_as_full_tree);
    CHECK(disj.num_terms == 0);
    CHECK(disj.num_pruned_terms == 0);
    CHECK(disj.num_infeasible_terms == 0);
    CHECK(disj.terms.empty());
  }
  SECTION("a later build without -F") {
    disj.params.set(intParam::PARTIAL_BB_KEEP_PRUNED_NODES, 0);
    disj.prepareDisjunction(solver.get());
    CHECK_FALSE(disj.built_as_full_tree);
    CHECK(disj.num_pruned_terms == 0);
    CHECK(disj.num_infeasible_terms == 0);
    for (const DisjunctiveTerm& term : disj.terms) {
      CHECK(term.type.empty());
    }
  }
}

// ------------------------- the default path is unchanged -------------------------
TEST_CASE("Without -F the terms are the active leaves only", "[full_tree]") {
  std::unique_ptr<OsiSolverInterface> solver = readInstance("p0033.mps.gz");
  PartialBBDisjunction disj(treeParams(4, false));
  disj.prepareDisjunction(solver.get());
  CHECK_FALSE(disj.built_as_full_tree);
  CHECK(disj.num_pruned_terms == 0);
  CHECK(disj.num_infeasible_terms == 0);
  CHECK(disj.num_terms == (int) disj.terms.size() + (disj.integer_sol.empty() ? 0 : 1));
  for (const DisjunctiveTerm& term : disj.terms) {
    CHECK(term.type.empty());
    CHECK(term.is_feasible);
  }
}

// ------------------------- ported from spkelle2/vpc (test/TestVPCEventHandler.cpp) -------------------------
TEST_CASE("Full tree: p0033 with strong branching (complement) terms", "[full_tree]") {
  std::unique_ptr<OsiSolverInterface> solver = readInstance("p0033.mps.gz");
  PartialBBDisjunction disj(treeParams(7, true));
  disj.prepareDisjunction(solver.get());
  requireFullTreeFields(&disj);
  CHECK(disj.integer_sol.empty());
  CHECK(disj.integer_obj > 1e300);

  // The root fixes x14 <= 0, so its complement x14 >= 1 is a term, and every other term starts with x14 <= 0
  int num_complement = 0;
  for (const DisjunctiveTerm& term : disj.terms) {
    REQUIRE(!term.changed_var.empty());
    if (term.changed_var.size() == 1) {
      CHECK(term.changed_var[0] == 14);
      CHECK(term.changed_bound[0] == 0);
      CHECK(term.changed_value[0] == 1.);
      CHECK(term.type == "complement");
    } else {
      CHECK(term.changed_var[0] == 14);
      CHECK(term.changed_bound[0] == 1);
      CHECK(term.changed_value[0] == 0.);
    }
    num_complement += (term.type == "complement");
  }
  CHECK(num_complement >= 1);

  // The terms, as in spkelle2/vpc
  const std::vector<std::vector<int> > var = {
    {14}, {14, 10, 15}, {14, 10, 15}, {14, 10, 0}, {14, 10, 0, 30}, {14, 10, 0, 30, 9}, {14, 10, 0, 30, 9}
  };
  const std::vector<std::vector<int> > bound = {
    {0}, {1, 0, 1}, {1, 0, 0}, {1, 1, 1}, {1, 1, 0, 0}, {1, 1, 0, 1, 1}, {1, 1, 0, 1, 0}
  };
  const std::vector<std::vector<double> > value = {
    {1}, {0, 1, 0}, {0, 1, 1}, {0, 0, 0}, {0, 0, 1, 1}, {0, 0, 1, 0, 0}, {0, 0, 1, 0, 1}
  };
  const std::vector<std::string> term_type = {
    "complement", "leaf", "leaf", "complement", "complement", "leaf", "leaf"
  };
  INFO("p0033 -d 7 -F 1: " << disj.name);
  REQUIRE(disj.num_terms == (int) var.size());
  for (int i = 0; i < disj.num_terms; i++) {
    CHECK(disj.terms[i].changed_var == var[i]);
    CHECK(disj.terms[i].changed_bound == bound[i]);
    CHECK(disj.terms[i].changed_value == value[i]);
    CHECK(disj.terms[i].type == term_type[i]);
  }
}

TEST_CASE("Full tree: bm23 with pruned and complement terms", "[full_tree]") {
  std::unique_ptr<OsiSolverInterface> solver = readInstance("bm23.mps.gz");
  PartialBBDisjunction disj(treeParams(69, true));
  disj.prepareDisjunction(solver.get());
  requireFullTreeFields(&disj);

  int num_pruned = 0, num_complement = 0, num_leaf = 0;
  for (const DisjunctiveTerm& term : disj.terms) {
    num_pruned += (term.type == "pruned");
    num_complement += (term.type == "complement");
    num_leaf += (term.type == "leaf");
  }
  CHECK(num_leaf == 64);
  CHECK(num_pruned == 2);
  CHECK(num_complement == 3);
  CHECK(num_leaf + num_pruned + num_complement == disj.num_terms);

  // The two pruned terms, as in spkelle2/vpc
  const std::vector<std::vector<int> > var = {
    {16, 13, 10, 7, 12, 21, 17, 22, 11, 15},
    {16, 13, 10, 7, 12, 21, 17, 22, 11, 8}
  };
  const std::vector<std::vector<int> > bound = {
    {0, 1, 1, 1, 1, 1, 1, 1, 1, 1},
    {0, 1, 1, 1, 1, 1, 1, 1, 0, 1}
  };
  const std::vector<std::vector<double> > value = {
    {1, 0, 0, 0, 0, 0, 0, 0, 0, 0},
    {1, 0, 0, 0, 0, 0, 0, 0, 1, 0}
  };
  int pruned_ind = 0;
  for (const DisjunctiveTerm& term : disj.terms) {
    if (term.type == "pruned" && pruned_ind < (int) var.size()) {
      CHECK(term.changed_var == var[pruned_ind]);
      CHECK(term.changed_bound == bound[pruned_ind]);
      CHECK(term.changed_value == value[pruned_ind]);
      pruned_ind++;
    }
  }

  // No two terms are the same
  for (int i = 0; i < disj.num_terms; i++) {
    for (int j = i + 1; j < disj.num_terms; j++) {
      if (disj.terms[i].changed_var == disj.terms[j].changed_var) {
        CHECK((disj.terms[i].changed_bound != disj.terms[j].changed_bound
              || disj.terms[i].changed_value != disj.terms[j].changed_value));
      }
    }
  }

  // Each term's LP, with the bounds as rows and the extended basis, ends as recorded
  int num_infeasible = 0;
  for (int term_ind = 0; term_ind < disj.num_terms; term_ind++) {
    OsiSolverInterface* termSolverPtr = nullptr;
    disj.getSolverForTerm(termSolverPtr, term_ind, solver.get(), false, .001, NULL, true);
    std::unique_ptr<OsiSolverInterface> termSolver(termSolverPtr);
    REQUIRE(termSolver != nullptr);
    if (termSolver->isProvenOptimal()) {
      CHECK(disj.terms[term_ind].is_feasible);
      CHECK(isVal(termSolver->getObjValue(), disj.terms[term_ind].obj, 1e-3));
      CHECK(disj.terms[term_ind].basis_extended != nullptr);
    } else {
      CHECK(termSolver->isProvenPrimalInfeasible());
      CHECK_FALSE(disj.terms[term_ind].is_feasible);
      num_infeasible++;
    }
  }
  CHECK(num_infeasible == disj.num_infeasible_terms);
}

TEST_CASE("Full tree: same cuts as from the active leaves alone", "[full_tree]") {
  // The full tree's leaf terms are the terms without -F (for the same tree), and the cuts depend on the feasible terms only.
  // Ported from spkelle2/vpc, with the number of terms with -F chosen so that both trees stop at the same place.
  std::unique_ptr<OsiSolverInterface> solver = readInstance("bm23.mps.gz");
  CglVPC partial_gen(treeParams(64, false), 0);
  CglVPC full_gen(treeParams(69, true), 0);
  std::unique_ptr<OsiSolverInterface> partial_solver(solver->clone());
  std::unique_ptr<OsiSolverInterface> full_solver(solver->clone());
  OsiCuts partial_cuts, full_cuts;
  partial_gen.generateCuts(*partial_solver, partial_cuts);
  full_gen.generateCuts(*full_solver, full_cuts);
  REQUIRE(partial_gen.disj() != nullptr);
  REQUIRE(full_gen.disj() != nullptr);

  // The full tree has more terms, but the same active leaves
  CHECK(full_gen.disj()->num_terms > partial_gen.disj()->num_terms);
  CHECK(full_gen.disj()->num_terms - full_gen.disj()->num_pruned_terms == partial_gen.disj()->num_terms);

  // The same number of cuts and about the same bound
  // (without -F, the bounds fixed at the root give one-sided cuts; with -F they are complement terms instead)
  partial_solver->applyCuts(partial_cuts);
  full_solver->applyCuts(full_cuts);
  partial_solver->resolve();
  full_solver->resolve();
  INFO("bm23: " << partial_cuts.sizeCuts() << " cuts without -F (LP " << partial_solver->getObjValue() << "), "
      << full_cuts.sizeCuts() << " with -F 1 (LP " << full_solver->getObjValue() << ")");
  CHECK(partial_cuts.sizeCuts() == full_cuts.sizeCuts());
  CHECK(isVal(partial_solver->getObjValue(), full_solver->getObjValue(), .1));
}

TEST_CASE("Full tree: no term changes the bound of a continuous variable", "[full_tree]") {
  std::unique_ptr<OsiSolverInterface> solver = readInstance("dcmulti.mps.gz");
  for (const int num_terms : { 2, 8, 32 }) {
    PartialBBDisjunction disj(treeParams(num_terms, true));
    disj.prepareDisjunction(solver.get());
    INFO("dcmulti -d " << num_terms);
    if (disj.terms.empty()) {
      continue;
    }
    requireFullTreeFields(&disj);
    for (const DisjunctiveTerm& term : disj.terms) {
      for (const int col : term.changed_var) {
        CHECK(solver->isInteger(col));
      }
    }
  }
}

// ------------------------- invariants -------------------------
TEST_CASE("Full tree invariants: bm23", "[full_tree][cut_validity]") {
  requireFullTreeInvariants("bm23.mps.gz", 2, 34.);
  requireFullTreeInvariants("bm23.mps.gz", 8, 34.);
}

TEST_CASE("Full tree invariants: p0033", "[full_tree][cut_validity]") {
  requireFullTreeInvariants("p0033.mps.gz", 2, 3089.);
  requireFullTreeInvariants("p0033.mps.gz", 8, 3089.);
}

TEST_CASE("Full tree invariants: lseu", "[full_tree][cut_validity]") {
  requireFullTreeInvariants("lseu.mps.gz", 2, 1120.);
  requireFullTreeInvariants("lseu.mps.gz", 8, 1120.);
}

TEST_CASE("Full tree invariants: p0201", "[full_tree][cut_validity]") {
  requireFullTreeInvariants("p0201.mps.gz", 2, 7615.);
  requireFullTreeInvariants("p0201.mps.gz", 8, 7615.);
}

TEST_CASE("Full tree invariants: egout (continuous variables)", "[full_tree][cut_validity]") {
  requireFullTreeInvariants("egout.mps.gz", 2, 568.1007);
  requireFullTreeInvariants("egout.mps.gz", 8, 568.1007);
}

TEST_CASE("Full tree invariants: misc04 (nodes removed from the tree by a new incumbent)", "[full_tree][cut_validity]") {
  // A better solution found by strong branching makes Cbc remove two nodes from the tree (CbcTree::cleanTree)
  // without a node event; their children must be pruned terms, or the terms do not cover the problem
  requireFullTreeInvariants("misc04.mps.gz", 8, 2666.699);
}

TEST_CASE("Full tree invariants: misc02 (Cbc status 1 after the stop)", "[full_tree][cut_validity]") {
  // After the event handler stops the tree, Cbc calls it again (progress event) and then reports status 1;
  // the full tree was saved, so it is used
  requireFullTreeInvariants("misc02.mps.gz", 8, 1690.);
}

// ------------------------- time limit -------------------------
TEST_CASE("Full tree: a tight time limit ends the disjunction cleanly", "[full_tree]") {
  // Saving the full tree solves two LPs per term; a stop on time while saving must not be an error (#81, #100)
  std::unique_ptr<OsiSolverInterface> solver = readInstance("air04.mps.gz");
  for (const double timelimit : { 1., 2. }) {
    VPCParameters params = treeParams(64, true);
    params.set(doubleParam::TIMELIMIT, timelimit);
    CglVPC gen(params, 0);
    OsiCuts cuts;
    std::unique_ptr<OsiSolverInterface> copy(solver->clone());
    INFO("air04 -d 64 -F 1 -t " << timelimit);
    REQUIRE_NOTHROW(gen.generateCuts(*copy, cuts));
    WARN("air04 -d 64 -F 1 -t " << timelimit << ": exit reason "
        << CglVPC::ExitReasonName[static_cast<int>(gen.exitReason)] << ", " << cuts.sizeCuts() << " cuts");
    const PartialBBDisjunction* const disj = dynamic_cast<const PartialBBDisjunction*>(gen.disj());
    if (disj && disj->data.unsolved_child_lp) {
      CHECK(disj->terms.empty()); // discarded
    }
  }
}
