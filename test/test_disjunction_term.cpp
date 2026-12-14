/**
 * @file test_disjunction_term.cpp
 * @brief Unit test for Disjunction::getSolverForTerm (issue #98)
 *
 * The term solver must include the disjunction's common inequalities (common_ineqs),
 * as CglVPC::initializeSolverWithRootChanges does. Build and run with `make unit_test_disj_term`.
 */
#include <cstdio>
#include <limits>
#include <string>

#include <OsiClpSolverInterface.hpp>
#include <OsiRowCut.hpp>

#include "Disjunction.hpp"

namespace {
int num_failures = 0;

void check(bool cond, const std::string& what) {
  if (!cond) {
    std::printf("FAIL: %s\n", what.c_str());
    num_failures++;
  }
}

/// A disjunction whose terms are set by hand
class TestDisjunction : public Disjunction {
public:
  virtual TestDisjunction* clone() const { return new TestDisjunction(*this); }
  virtual DisjExitReason prepareDisjunction(const OsiSolverInterface* const si) { return DisjExitReason::SUCCESS_EXIT; }
};

/// min x + y, 0 <= x, y <= 1
void makeLP(OsiClpSolverInterface& solver) {
  const double collb[2] = {0., 0.};
  const double colub[2] = {1., 1.};
  const double obj[2] = {1., 1.};
  CoinPackedMatrix matrix(false, 0, 0);
  matrix.setDimensions(0, 2);
  solver.loadProblem(matrix, collb, colub, obj, NULL, NULL);
  solver.messageHandler()->setLogLevel(0);
  solver.initialSolve();
}

double termObj(const TestDisjunction& disj, const OsiSolverInterface& solver, const bool changeBounds) {
  OsiSolverInterface* termSolver = NULL;
  disj.getSolverForTerm(termSolver, 0, &solver, changeBounds, 1e-7, NULL);
  if (!termSolver) {
    return std::numeric_limits<double>::quiet_NaN();
  }
  const double obj = termSolver->getObjValue();
  delete termSolver;
  return obj;
}
} // namespace

int main() {
  OsiClpSolverInterface solver;
  makeLP(solver);
  check(solver.isProvenOptimal() && solver.getObjValue() == 0., "LP optimum is 0");

  TestDisjunction disj;
  disj.num_terms = 1;
  DisjunctiveTerm term;
  term.obj = std::numeric_limits<double>::max(); // no stored value to compare with
  term.changed_var = {0};
  term.changed_bound = {0}; // lower bound
  term.changed_value = {0.25}; // x >= 0.25
  disj.terms.push_back(term);

  // Without common inequalities, the term optimum is 0.25
  check(termObj(disj, solver, true) == 0.25, "term without common inequality: objective 0.25 (bounds)");
  check(termObj(disj, solver, false) == 0.25, "term without common inequality: objective 0.25 (rows)");

  // Common inequality x + y >= 1.5 holds in every term
  OsiRowCut common;
  const int ind[2] = {0, 1};
  const double el[2] = {1., 1.};
  common.setRow(2, ind, el, false);
  common.setLb(1.5);
  common.setUb(solver.getInfinity());
  disj.common_ineqs.push_back(common);

  check(termObj(disj, solver, true) == 1.5, "term with common inequality: objective 1.5 (bounds)");
  check(termObj(disj, solver, false) == 1.5, "term with common inequality: objective 1.5 (rows)");

  // The original solver is unchanged
  check(solver.getNumRows() == 0, "original solver has no rows");

  if (num_failures == 0) {
    std::printf("All disjunction term tests passed.\n");
    return 0;
  }
  std::printf("%d disjunction term test(s) failed.\n", num_failures);
  return 1;
}
