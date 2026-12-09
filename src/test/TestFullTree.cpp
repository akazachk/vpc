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
#include <algorithm> // count, max, min
#include <cmath> // abs
#include <limits>
#include <memory> // unique_ptr
#include <string>
#include <utility> // pair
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
  // In spkelle2/vpc this is -d 7, because there -d counted every term of the full tree (7 here);
  // -d now counts the active leaves only (4 here), and -d 4 gives the same tree
  std::unique_ptr<OsiSolverInterface> solver = readInstance("p0033.mps.gz");
  PartialBBDisjunction disj(treeParams(4, true));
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
  INFO("p0033 -d 4 -F 1: " << disj.name);
  REQUIRE(disj.num_terms == (int) var.size());
  for (int i = 0; i < disj.num_terms; i++) {
    CHECK(disj.terms[i].changed_var == var[i]);
    CHECK(disj.terms[i].changed_bound == bound[i]);
    CHECK(disj.terms[i].changed_value == value[i]);
    CHECK(disj.terms[i].type == term_type[i]);
  }
}

TEST_CASE("Full tree: bm23 with pruned and complement terms", "[full_tree]") {
  // In spkelle2/vpc this is -d 69, because there -d counted every term of the full tree (69 here);
  // -d now counts the active leaves only (64 here), and -d 64 gives the same tree
  std::unique_ptr<OsiSolverInterface> solver = readInstance("bm23.mps.gz");
  PartialBBDisjunction disj(treeParams(64, true));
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
  // Ported from spkelle2/vpc, where -F needed -d 69 to stop where -d 64 stops without it; -d now counts active leaves only.
  std::unique_ptr<OsiSolverInterface> solver = readInstance("bm23.mps.gz");
  CglVPC partial_gen(treeParams(64, false), 0);
  CglVPC full_gen(treeParams(64, true), 0);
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

namespace {
/// The bounds of the integer variables of \p solver in a term: the original bounds, tightened by the common changes of
/// \p disj and by the changes of \p term (values as integers, see integerBoundValue); continuous variables are left out
std::vector<std::pair<double, double> > integerBoundsOfTerm(const OsiSolverInterface* const solver,
    const Disjunction* const disj, const DisjunctiveTerm& term) {
  std::vector<std::pair<double, double> > bounds(solver->getNumCols());
  for (int col = 0; col < solver->getNumCols(); col++) {
    bounds[col] = std::make_pair(solver->getColLower()[col], solver->getColUpper()[col]);
  }
  auto tighten = [&](const int col, const int bound, const double val) {
    if (!solver->isInteger(col)) {
      return;
    }
    const double v = integerBoundValue(bound, val);
    if (bound <= 0) {
      bounds[col].first = std::max(bounds[col].first, v);
    } else {
      bounds[col].second = std::min(bounds[col].second, v);
    }
  };
  for (int i = 0; i < (int) disj->common_changed_var.size(); i++) {
    tighten(disj->common_changed_var[i], disj->common_changed_bound[i], disj->common_changed_value[i]);
  }
  for (int i = 0; i < (int) term.changed_var.size(); i++) {
    tighten(term.changed_var[i], term.changed_bound[i], term.changed_value[i]);
  }
  for (int col = solver->getNumCols() - 1; col >= 0; col--) {
    if (!solver->isInteger(col)) {
      bounds[col] = std::make_pair(0., 0.);
    }
  }
  return bounds;
} /* integerBoundsOfTerm */

/// With -F, -d \p num_terms counts active leaves only: check that the tree branches as without -F
void requireSameBranchingWithFullTree(const std::string& instance, const int num_terms) {
  std::unique_ptr<OsiSolverInterface> solver = readInstance(instance);
  PartialBBDisjunction partial(treeParams(num_terms, false));
  PartialBBDisjunction full(treeParams(num_terms, true));
  const DisjExitReason partial_status = partial.prepareDisjunction(solver.get());
  const DisjExitReason full_status = full.prepareDisjunction(solver.get());
  INFO(instance << " -d " << num_terms << ": " << partial.num_terms << " terms without -F, "
      << full.num_terms << " with -F 1 (" << full.num_pruned_terms << " pruned or complement, "
      << full.num_infeasible_terms << " infeasible)");
  // Without -F, a tree that Cbc reports with status 1 after the stop is given up (bad status, e.g., misc02 -d 4);
  // with -F, the saved full tree is used (see PartialBBDisjunction::prepareDisjunction). The terms are the same.
  const bool badStatusWithoutF = (partial_status == DisjExitReason::UNKNOWN && full_status == DisjExitReason::SUCCESS_EXIT);
  CHECK((partial_status == full_status || badStatusWithoutF));
  CHECK(partial.data.num_partial_bb_nodes == full.data.num_partial_bb_nodes);
  CHECK(partial.data.num_nodes_on_tree == full.data.num_nodes_on_tree);
  if (full_status != DisjExitReason::SUCCESS_EXIT) {
    return;
  }
  requireFullTreeFields(&full);
  // Every term without -F is a leaf term with -F, plus the pruned and complement terms
  // (the integer-feasible solution, a term of its own without -F, is in a term of the full tree)
  CHECK(full.num_terms >= (int) partial.terms.size());
  // The integer-feasible solution is a term without -F, and in a pruned term with -F
  CHECK(partial.integer_sol.empty() == full.integer_sol.empty());

  // The feasible leaf terms with -F are the terms without -F (the infeasible children of active nodes are dropped there)
  std::vector<std::vector<std::pair<double, double> > > partial_bounds, full_bounds;
  std::vector<double> partial_obj, full_obj;
  for (const DisjunctiveTerm& term : partial.terms) {
    partial_bounds.push_back(integerBoundsOfTerm(solver.get(), &partial, term));
    partial_obj.push_back(term.obj);
  }
  int num_leaf = 0;
  for (const DisjunctiveTerm& term : full.terms) {
    num_leaf += (term.type == "leaf");
    if (term.type == "leaf" && term.is_feasible) {
      full_bounds.push_back(integerBoundsOfTerm(solver.get(), &full, term));
      full_obj.push_back(term.obj);
    }
  }
  // Without -F, the limit counts the active leaves and the integer-feasible solution
  CHECK(num_leaf + (full.integer_sol.empty() ? 0 : 1) >= num_terms);
  REQUIRE(full_bounds.size() == partial_bounds.size());
  CHECK(partial.num_terms == (int) full_bounds.size() + (partial.integer_sol.empty() ? 0 : 1));
  for (int i = 0; i < (int) partial_bounds.size(); i++) {
    bool found = false;
    for (int j = 0; j < (int) full_bounds.size() && !found; j++) {
      if (partial_bounds[i] == full_bounds[j]) {
        found = true;
        CHECK(isVal(partial_obj[i], full_obj[j], 1e-6 * std::max(1., std::abs(partial_obj[i]))));
      }
    }
    INFO("term " << i << " without -F: " << partial.terms[i].name);
    CHECK(found);
  }
} /* requireSameBranchingWithFullTree */
} // namespace

TEST_CASE("Full tree: -d counts active leaves, so -F branches as without it", "[full_tree]") {
  for (const int num_terms : { 2, 4, 8 }) {
    requireSameBranchingWithFullTree("bm23.mps.gz", num_terms);
    requireSameBranchingWithFullTree("p0033.mps.gz", num_terms);
    requireSameBranchingWithFullTree("p0282.mps.gz", num_terms);
  }
  // misc04 -d 4 and -d 6 find an integer-feasible solution, which the limit counts as a leaf with -F too
  // (at -d 6, it is found by a heuristic, so it is in a leaf term with -F, and the full tree has 6 terms, 7 without -F);
  // misc02 -d 4 is given up without -F (Cbc status 1 after the stop) but has the same tree
  requireSameBranchingWithFullTree("misc04.mps.gz", 4);
  requireSameBranchingWithFullTree("misc04.mps.gz", 6);
  requireSameBranchingWithFullTree("misc02.mps.gz", 4);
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

TEST_CASE("Full tree invariants: misc04 (an integer-feasible solution)", "[full_tree][cut_validity]") {
  // This was misc04 -d 8, which, when -d counted every term of the full tree, stopped after a better solution
  // made Cbc remove nodes from the tree; now -d 8 solves misc04 in the tree, as without -F
  // (see the misc07 test below for the removed nodes). At -d 6 the tree has an integer-feasible solution.
  requireFullTreeInvariants("misc04.mps.gz", 6, 2666.699);
}

TEST_CASE("Full tree: nodes removed from the tree by a new incumbent", "[full_tree]") {
  // A better solution makes Cbc remove nodes from the tree (CbcTree::cleanTree) without a node event;
  // their children must be pruned terms, or the terms do not cover the problem (not a full binary tree).
  // When -d counted every term of the full tree, misc04 -d 8 did this; with -d counting active leaves,
  // misc07 with node comparison strategy 3 (-s 3) at -d 64 does (one node removed; 63 active leaves and 1073 terms in all).
  std::unique_ptr<OsiSolverInterface> solver = readInstance("misc07.mps.gz");
  VPCParameters params = treeParams(64, true);
  params.set(intParam::PARTIAL_BB_STRATEGY, 3);
  PartialBBDisjunction disj(params);
  REQUIRE(disj.prepareDisjunction(solver.get()) == DisjExitReason::SUCCESS_EXIT);
  // The premise: Cbc removed at least one node from the tree (if it no longer does, this test no longer tests that path)
  REQUIRE(disj.data.num_cleaned_nodes >= 1);
  requireFullTreeFields(&disj);
  CHECK(!disj.integer_sol.empty());
  CHECK(disj.num_terms - disj.num_pruned_terms + 1 >= 64); // the limit counts the integer-feasible solution as a leaf
}

TEST_CASE("Full tree invariants: misc02 (Cbc status 1 after the stop)", "[full_tree][cut_validity]") {
  // After the event handler stops the tree, Cbc calls it again (progress event) and then reports status 1;
  // the full tree was saved, so it is used. This was misc02 -d 8 when -d counted every term of the full tree;
  // now -d 8 solves misc02 in the tree, and -d 4 stops it with status 1 afterwards (without -F, the tree is given up).
  requireFullTreeInvariants("misc02.mps.gz", 4, 1690.);
}

// ------------------------- time limit -------------------------
TEST_CASE("Full tree: a disjunction discarded while saving has no term counts left", "[full_tree]") {
  // p0282 -d 2 -F 1 saves 82 terms (80 of them root complements) in a few hundredths of a second, so with these time limits
  // the saving usually stops partway, after some pruned or complement terms were counted; the discarded disjunction must
  // not keep those counts (NUM ACTIVE LEAF TERMS = num_terms - num_pruned_terms would be negative) or built_as_full_tree
  std::unique_ptr<OsiSolverInterface> solver = readInstance("p0282.mps.gz");
  int num_discarded = 0;
  for (const double timelimit : { 0.005, 0.01, 0.02, 0.03, 0.04, 0.05 }) {
    VPCParameters params = treeParams(2, true);
    params.set(doubleParam::TIMELIMIT, timelimit);
    CglVPC gen(params, 0);
    OsiCuts cuts;
    std::unique_ptr<OsiSolverInterface> copy(solver->clone());
    INFO("p0282 -d 2 -F 1 -t " << timelimit);
    REQUIRE_NOTHROW(gen.generateCuts(*copy, cuts));
    const PartialBBDisjunction* const disj = dynamic_cast<const PartialBBDisjunction*>(gen.disj());
    if (disj && disj->data.unsolved_child_lp) {
      num_discarded++;
      CHECK(disj->terms.empty());
      CHECK(disj->num_terms == 0);
      CHECK(disj->num_pruned_terms == 0);
      CHECK(disj->num_infeasible_terms == 0);
      CHECK_FALSE(disj->built_as_full_tree);
    }
  }
  WARN("p0282 -d 2 -F 1: " << num_discarded << " of 6 time limits discarded the disjunction");
}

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
      CHECK(disj->num_pruned_terms == 0);
      CHECK(disj->num_infeasible_terms == 0);
      CHECK_FALSE(disj->built_as_full_tree);
    }
  }
}
