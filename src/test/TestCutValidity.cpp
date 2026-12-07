/**
 * @file TestCutValidity.cpp
 * @brief Tests of the LP-based cut-validity check (CutValidity.hpp) on VPCs from a partial branch-and-bound tree
 *
 * VPCs are generated through the library, as main.cpp does for the first round with default settings
 * (CglVPC::generateCuts on the LP relaxation, with -d terms), and every cut is checked on every term of the disjunction.
 */
#include <algorithm> // max
#include <cmath> // abs, isnan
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
#ifdef USE_CLP
#include <OsiClpSolverInterface.hpp>
#endif

#include "CglVPC.hpp"
#include "CutValidity.hpp"
#include "Disjunction.hpp"
#include "SolverHelper.hpp" // initializeSolver, checkSolverOptimality
#include "VPCParameters.hpp"

namespace {

/// The LP relaxation of an instance, VPCs generated from it, and the disjunction they came from
struct GeneratedVPCs {
  std::unique_ptr<OsiSolverInterface> solver; ///< LP relaxation (solved), as passed to CglVPC::generateCuts
  OsiCuts cuts;                               ///< cuts from one round of CglVPC (VPCs and one-sided cuts from root changes)
  std::unique_ptr<Disjunction> disj;          ///< copy of the generator's disjunction
  CglVPC::ExitReason exit_reason = CglVPC::ExitReason::UNKNOWN;
};

/// Read \p instance (in data/instances/original/miplib2), solve its LP relaxation, and generate one round of VPCs with \p num_terms terms
void generateVPCs(GeneratedVPCs& out, const std::string& instance, const int num_terms) {
  const std::string filename = requireInstance(instance);
  OsiSolverInterface* solver = nullptr;
  initializeSolver(solver, filename, 0, 60., NULL);
  REQUIRE(solver != nullptr);
  out.solver.reset(solver);
  solver->initialSolve();
  REQUIRE(checkSolverOptimality(solver, false));

  VPCParametersNamespace::VPCParameters params;
  params.set(VPCParametersNamespace::intParam::DISJ_TERMS, num_terms);
  CglVPC gen(params, 0);
  gen.generateCuts(*solver, out.cuts);
  out.exit_reason = gen.exitReason;
  REQUIRE(gen.disj() != nullptr);
  out.disj.reset(gen.disj()->clone());
} /* generateVPCs */

#ifdef USE_CBC
/// Solve the MILP with Cbc (no cuts or heuristics needed for these small instances); returns the optimal solution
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

/// Generate VPCs on \p instance with \p num_terms terms and require that every cut passes on every term
void requireAllVPCsValid(const std::string& instance, const int num_terms, const double ip_obj) {
  GeneratedVPCs gen;
  generateVPCs(gen, instance, num_terms);
  INFO(instance << " -d " << num_terms << ": exit reason " << CglVPC::ExitReasonName[static_cast<int>(gen.exit_reason)]);
  REQUIRE(gen.cuts.sizeRowCuts() > 0);
  REQUIRE(gen.disj->terms.size() >= 2);

  const CutValidityResult result = checkCutsOnDisjunction(gen.solver.get(), gen.disj.get(), gen.cuts);
  INFO(result.toString());
  WARN(instance << " -d " << num_terms << ": " << result.toString());
  CHECK(result.num_cuts == gen.cuts.sizeRowCuts());
  CHECK(result.num_terms_checked > 0);
  CHECK(result.num_terms_checked + result.num_terms_infeasible == result.num_terms);
  CHECK(result.errors.empty());
  CHECK(result.violations.empty());
  CHECK(result.passed());

#ifdef USE_CBC
  // No cut removes an optimal solution of the MILP
  double obj = 0.;
  const std::vector<double> sol = solveMILP(gen.solver.get(), obj);
  CHECK(obj == Approx(ip_obj).margin(1e-6));
  std::vector<std::string> errors;
  const std::vector<CutViolation> sol_violations = checkCutsOnSolution(gen.cuts, sol, errors);
  CHECK(errors.empty());
  for (const CutViolation& v : sol_violations) {
    INFO(v.toString());
    CHECK(false);
  }
#else
  (void) ip_obj;
#endif
} /* requireAllVPCsValid */

} // namespace

TEST_CASE("Every VPC is valid on every term: bm23 -d 8", "[cut_validity]") {
  requireAllVPCsValid("bm23.mps.gz", 8, 34.); // IP optimum from data/ip_obj.csv
}

TEST_CASE("Every VPC is valid on every term: p0033 -d 8", "[cut_validity]") {
  requireAllVPCsValid("p0033.mps.gz", 8, 3089.); // IP optimum from data/ip_obj.csv
}

TEST_CASE("The cut-validity check reports an invalid cut", "[cut_validity]") {
  GeneratedVPCs gen;
  generateVPCs(gen, "bm23.mps.gz", 8);
  const CutValidityResult before = checkCutsOnDisjunction(gen.solver.get(), gen.disj.get(), gen.cuts);
  REQUIRE(before.passed());
  REQUIRE(before.num_cuts > 0);

  // Take the last cut (a VPC, not a one-sided cut from a root bound change) and the term on which it is tightest
  const int cut_ind = before.num_cuts - 1;
  int term_ind = -1;
  double min_val = 0.;
  for (int t = 0; t < before.num_terms; t++) {
    const double val = before.min_activity[cut_ind][t];
    if (!std::isnan(val) && (term_ind < 0 || val < min_val)) {
      term_ind = t;
      min_val = val;
    }
  }
  REQUIRE(term_ind >= 0);
  const CutValidityOptions options;

  SECTION("rhs raised within the tolerance: still valid") {
    OsiCuts cuts = gen.cuts;
    cuts.rowCutPtr(cut_ind)->setLb(min_val + 0.5 * cutValidityTolerance(min_val, cutMaxAbsCoeff(cuts.rowCut(cut_ind)), options));
    const CutValidityResult result = checkCutsOnDisjunction(gen.solver.get(), gen.disj.get(), cuts, options);
    INFO(result.toString());
    CHECK(result.passed());
  }

  SECTION("rhs raised above the minimum over a term: reported") {
    OsiCuts cuts = gen.cuts;
    const double new_rhs = min_val + 1e-3 * std::max(1., std::abs(min_val));
    cuts.rowCutPtr(cut_ind)->setLb(new_rhs);
    const CutValidityResult result = checkCutsOnDisjunction(gen.solver.get(), gen.disj.get(), cuts, options);
    INFO(result.toString());
    CHECK_FALSE(result.passed());
    CHECK(result.errors.empty());
    REQUIRE_FALSE(result.violations.empty());
    bool found = false;
    for (const CutViolation& v : result.violations) {
      CHECK(v.cut_index == cut_ind); // the other cuts are unchanged
      if (v.source == CutViolationSource::TERM) {
        CHECK_FALSE(v.upper);
        CHECK(v.rhs == new_rhs);
        CHECK(v.value < new_rhs - v.tol);
        if (v.term_index == term_ind) {
          found = true;
          CHECK(v.value == Approx(min_val).margin(1e-9));
        }
      }
    }
    CHECK(found);
  }

  SECTION("a cut that removes a known solution: reported") {
    // The disjunction's integer solution, if any, and otherwise a made-up point, both checked with checkCutsOnSolution
    std::vector<double> sol = gen.disj->integer_sol;
    if (sol.empty()) {
      sol.assign(gen.solver->getColSolution(), gen.solver->getColSolution() + gen.solver->getNumCols());
    }
    OsiCuts cuts = gen.cuts;
    const OsiRowCut& cut = cuts.rowCut(cut_ind);
    double act = 0.;
    for (int k = 0; k < cut.row().getNumElements(); k++) {
      act += cut.row().getElements()[k] * sol[cut.row().getIndices()[k]];
    }
    cuts.rowCutPtr(cut_ind)->setLb(act + 1e-3 * std::max(1., std::abs(act)));
    std::vector<std::string> errors;
    const std::vector<CutViolation> violations = checkCutsOnSolution(cuts, sol, errors, options);
    CHECK(errors.empty());
    bool found = false;
    for (const CutViolation& v : violations) {
      INFO(v.toString());
      CHECK(v.source == CutViolationSource::KNOWN_SOLUTION);
      found = found || (v.cut_index == cut_ind);
    }
    CHECK(found);
  }
}

TEST_CASE("A term LP that stops without proof is an error, not a pass", "[cut_validity]") {
  GeneratedVPCs gen;
  generateVPCs(gen, "bm23.mps.gz", 8);
  // Allow no simplex iterations: the term LPs (whose bounds differ from the LP relaxation's) cannot be solved
  std::unique_ptr<OsiSolverInterface> limited(gen.solver->clone());
  limited->setIntParam(OsiMaxNumIteration, 0);
  limited->setIntParam(OsiMaxNumIterationHotStart, 0);
  const CutValidityResult result = checkCutsOnDisjunction(limited.get(), gen.disj.get(), gen.cuts);
  INFO(result.toString());
  CHECK_FALSE(result.passed());
  CHECK_FALSE(result.errors.empty());
  CHECK(result.violations.empty());
  CHECK(result.num_terms_infeasible == 0); // a stopped LP is not counted as infeasible
  CHECK(result.num_terms_checked == 0);
  CHECK(result.vacuous);
}

TEST_CASE("An objective limit on the given solver does not make terms look infeasible", "[cut_validity]") {
  GeneratedVPCs gen;
  generateVPCs(gen, "bm23.mps.gz", 8);
  // An invalid cut: the last cut's rhs raised far above its minimum over any term
  OsiCuts bad = gen.cuts;
  const int cut_ind = bad.sizeRowCuts() - 1;
  bad.rowCutPtr(cut_ind)->setLb(gen.cuts.rowCut(cut_ind).lb() + 100.);
  // A dual objective limit (e.g., a cutoff left by branch and bound) below every term's value:
  // Clp then stops with status 1 and secondary status 1, which OsiClp reports as proven primal infeasible
  std::unique_ptr<OsiSolverInterface> limited(gen.solver->clone());
  limited->setDblParam(OsiDualObjectiveLimit, -1.);
  limited->setDblParam(OsiPrimalObjectiveLimit, 1e10);
  const CutValidityResult result = checkCutsOnDisjunction(limited.get(), gen.disj.get(), bad);
  INFO(result.toString());
  CHECK(result.num_terms_infeasible == 0);
  CHECK(result.num_terms_checked == result.num_terms);
  CHECK(result.errors.empty());
  CHECK_FALSE(result.passed());
  bool found = false;
  for (const CutViolation& v : result.violations) {
    found = found || (v.cut_index == cut_ind && v.source == CutViolationSource::TERM);
  }
  CHECK(found);
}

#ifdef USE_CLP
TEST_CASE("Clp statuses: an unclean optimum or a stop on the objective limit is not a proof", "[cut_validity]") {
  OsiSolverInterface* si = nullptr;
  initializeSolver(si, requireInstance("bm23.mps.gz"), 0, 60., NULL);
  std::unique_ptr<OsiSolverInterface> solver(si);
  solver->initialSolve();
  OsiClpSolverInterface* const clp = dynamic_cast<OsiClpSolverInterface*>(solver.get());
  REQUIRE(clp != nullptr);
  ClpSimplex* const model = clp->getModelPtr();
  REQUIRE(model->status() == 0);
  REQUIRE(model->secondaryStatus() == 0);
  CHECK(getCutValidityLPStatus(solver.get()) == CutValidityLPStatus::OPTIMAL);

  // Optimal only before unscaling (secondary status 2, 3, 4): OsiClp still says proven optimal, the check does not
  for (const int sec : { 2, 3, 4 }) {
    model->setSecondaryStatus(sec);
    CHECK(solver->isProvenOptimal());
    CHECK(getCutValidityLPStatus(solver.get()) == CutValidityLPStatus::UNSOLVED);
  }

  // Status 1 with secondary status 1 is a stop on the dual objective limit: OsiClp says proven infeasible, the check does not
  model->setProblemStatus(1);
  model->setSecondaryStatus(1);
  CHECK(solver->isProvenPrimalInfeasible());
  CHECK(getCutValidityLPStatus(solver.get()) == CutValidityLPStatus::UNSOLVED);
  model->setSecondaryStatus(0);
  CHECK(getCutValidityLPStatus(solver.get()) == CutValidityLPStatus::INFEASIBLE);

  model->setProblemStatus(2);
  CHECK(getCutValidityLPStatus(solver.get()) == CutValidityLPStatus::UNBOUNDED);
  model->setProblemStatus(3); // iteration or time limit
  CHECK(getCutValidityLPStatus(solver.get()) == CutValidityLPStatus::UNSOLVED);
  model->setProblemStatus(4); // abandoned
  CHECK(getCutValidityLPStatus(solver.get()) == CutValidityLPStatus::UNSOLVED);
}
#endif

TEST_CASE("Infeasible terms are skipped, and a check with no feasible term is vacuous", "[cut_validity]") {
  GeneratedVPCs gen;
  generateVPCs(gen, "bm23.mps.gz", 8);
  const OsiSolverInterface* const solver = gen.solver.get();
  const int num_terms = gen.disj->terms.size();
  int col = -1;
  for (int j = 0; j < solver->getNumCols() && col < 0; j++) {
    if (solver->isInteger(j) && solver->getColUpper()[j] < 1e10) { col = j; }
  }
  REQUIRE(col >= 0);
  const double lb = solver->getColLower()[col];
  const double ub = solver->getColUpper()[col];

  // Three infeasible terms: a lower bound above the upper bound, an upper bound below the lower bound, and an inequality
  std::vector<DisjunctiveTerm> infeasible_terms(3);
  infeasible_terms[0].changed_var = { col }; infeasible_terms[0].changed_bound = { 0 }; infeasible_terms[0].changed_value = { ub + 1. };
  infeasible_terms[1].changed_var = { col }; infeasible_terms[1].changed_bound = { 1 }; infeasible_terms[1].changed_value = { lb - 1. };
  {
    OsiRowCut ineq;
    const double el = 1.;
    ineq.setRow(1, &col, &el);
    ineq.setLb(ub + 5.);
    ineq.setUb(COIN_DBL_MAX);
    infeasible_terms[2].ineqs.push_back(ineq);
  }
  for (DisjunctiveTerm& term : infeasible_terms) { term.is_feasible = true; } // the check must find out by itself

  SECTION("infeasible terms next to the real ones are skipped") {
    for (const DisjunctiveTerm& term : infeasible_terms) { gen.disj->terms.push_back(term); }
    gen.disj->num_terms = gen.disj->terms.size();
    const CutValidityResult result = checkCutsOnDisjunction(solver, gen.disj.get(), gen.cuts);
    INFO(result.toString());
    CHECK(result.num_terms_infeasible == 3);
    CHECK(result.num_terms_checked == num_terms);
    CHECK_FALSE(result.vacuous);
    CHECK(result.passed());
  }

  SECTION("only infeasible terms: vacuous, an error unless allowed") {
    gen.disj->terms = infeasible_terms;
    gen.disj->num_terms = gen.disj->terms.size();
    const CutValidityResult result = checkCutsOnDisjunction(solver, gen.disj.get(), gen.cuts);
    INFO(result.toString());
    CHECK(result.num_terms_infeasible == 3);
    CHECK(result.num_terms_checked == 0);
    CHECK(result.vacuous);
    CHECK(result.violations.empty());
    CHECK_FALSE(result.passed());
    CutValidityOptions options;
    options.allow_vacuous = true;
    const CutValidityResult allowed = checkCutsOnDisjunction(solver, gen.disj.get(), gen.cuts, options);
    CHECK(allowed.vacuous);
    CHECK(allowed.passed());
  }

  SECTION("no terms: vacuous, an error unless allowed") {
    gen.disj->terms.clear();
    gen.disj->num_terms = 0;
    const CutValidityResult result = checkCutsOnDisjunction(solver, gen.disj.get(), gen.cuts);
    INFO(result.toString());
    CHECK(result.num_terms == 0);
    CHECK(result.vacuous);
    CHECK_FALSE(result.passed());
    CutValidityOptions options;
    options.allow_vacuous = true;
    CHECK(checkCutsOnDisjunction(solver, gen.disj.get(), gen.cuts, options).passed());
  }
}
