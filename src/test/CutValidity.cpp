/**
 * @file CutValidity.cpp
 * @brief LP-based check that cuts are valid for every term of a disjunction (see CutValidity.hpp)
 */
#include "CutValidity.hpp"

#include <algorithm> // max
#include <cmath> // abs
#include <cstdio> // snprintf
#include <limits> // quiet_NaN
#include <memory> // unique_ptr

#include <OsiCuts.hpp>
#include <OsiRowCut.hpp>
#include <OsiSolverInterface.hpp>
#ifdef USE_CLP
#include <OsiClpSolverInterface.hpp>
#endif

#include "Disjunction.hpp"

namespace {

/// Values at or beyond this magnitude are treated as infinite (COIN-OR uses DBL_MAX or 1e30 for infinity)
constexpr double CUT_VALIDITY_INF = 1e30;

inline bool isInf(const double val) {
  return std::abs(val) >= CUT_VALIDITY_INF;
}

std::string fmt(const double val) {
  char buf[64];
  snprintf(buf, sizeof(buf), "%.10g", val);
  return std::string(buf);
}

using LPStatus = CutValidityLPStatus;

#ifdef USE_CLP
/// Tolerance for Clp's sums of primal and dual infeasibilities of a solution reported optimal (as isZero in checkSolverOptimality)
constexpr double CLP_INFEAS_TOL = 1e-7;

/// Whether a Clp solution reported optimal (status 0) still has infeasibilities after unscaling (secondary status != 0)
/// or nonzero sums of infeasibilities, so that it must be cleaned before it can be trusted
bool clpNeedsCleaning(const OsiClpSolverInterface* const clp) {
  const ClpSimplex* const model = clp->getModelPtr();
  return model->status() == 0
      && (model->secondaryStatus() != 0
          || std::abs(model->sumPrimalInfeasibilities()) > CLP_INFEAS_TOL
          || std::abs(model->sumDualInfeasibilities()) > CLP_INFEAS_TOL);
}
#endif
/// Describe why an LP stopped without a proof
std::string describeUnsolved(const OsiSolverInterface* const si) {
  std::string str;
  if (si->isIterationLimitReached()) { str += " iteration or time limit reached;"; }
  if (si->isAbandoned()) { str += " abandoned (numerical difficulties);"; }
#ifdef USE_CLP
  const OsiClpSolverInterface* const clp = dynamic_cast<const OsiClpSolverInterface*>(si);
  if (clp) {
    str += " Clp status " + std::to_string(clp->getModelPtr()->status())
        + ", secondary status " + std::to_string(clp->getModelPtr()->secondaryStatus()) + ";";
  }
#endif
  return str;
}

/// Set the time limit for the next solve (Clp only)
void setTimeLimit(OsiSolverInterface* const si, const double limit) {
#ifdef USE_CLP
  OsiClpSolverInterface* const clp = dynamic_cast<OsiClpSolverInterface*>(si);
  if (clp) {
    clp->getModelPtr()->setMaximumSeconds(limit > 0. ? limit : -1.);
  }
#endif
}

/// If a Clp solution reported optimal needs cleaning, clean it once (as checkSolverOptimality does)
void cleanIfNeeded(OsiSolverInterface* const si, const double limit) {
#ifdef USE_CLP
  OsiClpSolverInterface* const clp = dynamic_cast<OsiClpSolverInterface*>(si);
  if (clp && clpNeedsCleaning(clp)) {
    ClpSimplex* const model = clp->getModelPtr();
    const int sec = model->secondaryStatus();
    setTimeLimit(si, limit);
    if (sec == 3 || sec == 9 || (sec != 2 && sec != 4 && std::abs(model->sumPrimalInfeasibilities()) <= CLP_INFEAS_TOL)) {
      model->cleanup(2); // dual infeasibilities: clean with primal simplex
    } else {
      model->cleanup(1); // primal infeasibilities: clean with dual simplex
    }
  }
#else
  (void) si; (void) limit;
#endif
}

/// Re-solve (cleaning a solution that needs it); if that gives no proof, solve once more from scratch
LPStatus solveWithRetry(OsiSolverInterface* const si, const double limit) {
  setTimeLimit(si, limit);
  si->resolve();
  cleanIfNeeded(si, limit);
  LPStatus status = getCutValidityLPStatus(si);
  if (status == LPStatus::OPTIMAL) {
    return status;
  }
  // Clp occasionally reports infeasibility or unboundedness after a warm-started re-solve that a fresh solve does not confirm
  // (see checkSolverOptimality in SolverHelper.cpp), so every non-optimal status is confirmed with a fresh solve
  setTimeLimit(si, limit);
  si->initialSolve();
  cleanIfNeeded(si, limit);
  return getCutValidityLPStatus(si);
}

/// Activity a x of \p cut at \p x
double activity(const OsiRowCut& cut, const double* const x) {
  const int num_el = cut.row().getNumElements();
  const int* const ind = cut.row().getIndices();
  const double* const el = cut.row().getElements();
  double sum = 0.;
  for (int k = 0; k < num_el; k++) {
    sum += el[k] * x[ind[k]];
  }
  return sum;
}

/// Check every row cut against the point \p x (of length \p n), appending violations with source \p source
void checkCutsOnPoint(
    std::vector<CutViolation>& violations,
    std::vector<std::string>& errors,
    const OsiCuts& cuts,
    const double* const x,
    const int n,
    const CutViolationSource source,
    const CutValidityOptions& options) {
  const std::string what = (source == CutViolationSource::DISJ_INTEGER_SOL) ? "the disjunction's integer solution" : "the solution";
  for (int cut_ind = 0; cut_ind < cuts.sizeRowCuts(); cut_ind++) {
    const OsiRowCut& cut = cuts.rowCut(cut_ind);
    const int num_el = cut.row().getNumElements();
    const int* const ind = cut.row().getIndices();
    bool in_range = true;
    for (int k = 0; k < num_el; k++) {
      if (ind[k] < 0 || ind[k] >= n) { in_range = false; break; }
    }
    if (!in_range) {
      errors.push_back("cut " + std::to_string(cut_ind) + " has a column index outside [0, " + std::to_string(n)
          + "), the length of " + what);
      continue;
    }
    const double act = activity(cut, x);
    for (const bool upper : { false, true }) {
      const double rhs = upper ? cut.ub() : cut.lb();
      if (isInf(rhs)) { continue; }
      const double tol = cutValidityTolerance(rhs, cutMaxAbsCoeff(cut), options);
      const bool violated = upper ? (act > rhs + tol) : (act < rhs - tol);
      if (violated) {
        CutViolation v;
        v.cut_index = cut_ind;
        v.source = source;
        v.upper = upper;
        v.value = act;
        v.rhs = rhs;
        v.tol = tol;
        violations.push_back(v);
      }
    }
  } // loop over cuts
} /* checkCutsOnPoint */

/**
 * Build the LP of term \p term_ind of \p disj from \p solver,
 * as Disjunction::getSolverForTerm (with shouldChangeBounds = true) and CglVPC::setupConstraints do:
 * root changes, then the term's changed bounds, then the term's extra inequalities
 */
OsiSolverInterface* getTermSolver(const OsiSolverInterface* const solver, const Disjunction* const disj, const int term_ind) {
  OsiSolverInterface* termSolver = solver->clone();
  const DisjunctiveTerm& term = disj->terms[term_ind];

  for (int i = 0; i < (int) disj->common_changed_var.size(); i++) {
    const int col = disj->common_changed_var[i];
    const double val = disj->common_changed_value[i];
    if (disj->common_changed_bound[i] <= 0) {
      termSolver->setColLower(col, val);
    } else {
      termSolver->setColUpper(col, val);
    }
  }
#ifdef USE_COIN
  for (const OsiRowCut& ineq : disj->common_ineqs) {
    termSolver->applyRowCuts(1, &ineq);
  }
#endif

  for (int i = 0; i < (int) term.changed_var.size(); i++) {
    const int col = term.changed_var[i];
    const double val = term.changed_value[i];
    if (term.changed_bound[i] <= 0) {
      termSolver->setColLower(col, val);
    } else {
      termSolver->setColUpper(col, val);
    }
  }
#ifdef USE_COIN
  for (const OsiRowCut& ineq : term.ineqs) {
    termSolver->applyRowCuts(1, &ineq);
  }
#endif

  // Minimize, with no objective offset (values are computed as a x from the solution, so the offset would not matter anyway)
  termSolver->setObjSense(1.);
  termSolver->setDblParam(OsiDblParam::OsiObjOffset, 0.);
  // Remove any objective limits (e.g., a cutoff left by branch and bound): with them, a solve can stop early
  // on a status that looks like (or is reported as) infeasibility
  termSolver->setDblParam(OsiDblParam::OsiDualObjectiveLimit, COIN_DBL_MAX);
  termSolver->setDblParam(OsiDblParam::OsiPrimalObjectiveLimit, -COIN_DBL_MAX);
  return termSolver;
} /* getTermSolver */

} // namespace

CutValidityLPStatus getCutValidityLPStatus(const OsiSolverInterface* const si) {
  if (si->isAbandoned()) {
    return LPStatus::UNSOLVED;
  }
#ifdef USE_CLP
  const OsiClpSolverInterface* const clp = dynamic_cast<const OsiClpSolverInterface*>(si);
  if (clp) {
    // OsiClp's isProvenOptimal and isProvenPrimalInfeasible do not look at the secondary status, so read Clp's status directly:
    // status 0 counts as optimal only with secondary status 0 and no infeasibilities left (otherwise it needed cleaning),
    // status 1 counts as infeasible only if it is not a stop on the dual objective limit (secondary status 1)
    const ClpSimplex* const model = clp->getModelPtr();
    const int status = model->status();
    const int sec = model->secondaryStatus();
    if (status == 0) {
      return clpNeedsCleaning(clp) ? LPStatus::UNSOLVED : LPStatus::OPTIMAL;
    } else if (status == 1) {
      return (sec == 1) ? LPStatus::UNSOLVED : LPStatus::INFEASIBLE;
    } else if (status == 2) {
      return LPStatus::UNBOUNDED;
    }
    return LPStatus::UNSOLVED;
  }
#endif
  if (si->isProvenOptimal()) {
    return LPStatus::OPTIMAL;
  } else if (si->isPrimalObjectiveLimitReached() || si->isDualObjectiveLimitReached()) {
    return LPStatus::UNSOLVED;
  } else if (si->isProvenPrimalInfeasible()) {
    return LPStatus::INFEASIBLE;
  } else if (si->isProvenDualInfeasible()) {
    return LPStatus::UNBOUNDED;
  }
  return LPStatus::UNSOLVED;
} /* getCutValidityLPStatus */

double cutValidityTolerance(const double rhs, const double max_abs_coeff, const CutValidityOptions& options) {
  return options.rel_tol * std::max({1., std::abs(rhs), std::abs(max_abs_coeff)});
} /* cutValidityTolerance */

double cutMaxAbsCoeff(const OsiRowCut& cut) {
  double val = 0.;
  for (int k = 0; k < cut.row().getNumElements(); k++) {
    val = std::max(val, std::abs(cut.row().getElements()[k]));
  }
  return val;
} /* cutMaxAbsCoeff */

std::string CutViolation::toString() const {
  std::string str = "cut " + std::to_string(cut_index) + " ";
  switch (source) {
    case CutViolationSource::TERM:
      str += "term " + std::to_string(term_index) + ": " + (upper ? "max " : "min ");
      break;
    case CutViolationSource::DISJ_INTEGER_SOL:
      str += "disjunction's integer solution: activity ";
      break;
    case CutViolationSource::KNOWN_SOLUTION:
      str += "known solution: activity ";
      break;
  }
  str += fmt(value) + (upper ? " > ub " : " < rhs ") + fmt(rhs) + " (tol " + fmt(tol) + ")";
  return str;
} /* CutViolation::toString */

std::string CutValidityResult::toString() const {
  std::string str = std::to_string(num_cuts) + " cuts, " + std::to_string(num_terms) + " terms ("
      + std::to_string(num_terms_checked) + " checked, " + std::to_string(num_terms_infeasible) + " infeasible): "
      + std::to_string(violations.size()) + " violations, " + std::to_string(errors.size()) + " errors; "
      + "max scaled violation " + fmt(max_scaled_violation) + (vacuous ? "; vacuous (no feasible term)" : "") + "\n";
  for (const CutViolation& v : violations) {
    str += "  violation: " + v.toString() + "\n";
  }
  for (const std::string& e : errors) {
    str += "  error: " + e + "\n";
  }
  return str;
} /* CutValidityResult::toString */

CutValidityResult checkCutsOnDisjunction(
    const OsiSolverInterface* const solver,
    const Disjunction* const disj,
    const OsiCuts& cuts,
    const CutValidityOptions& options) {
  CutValidityResult result;
  if (!solver || !disj) {
    result.errors.push_back("no solver or no disjunction given");
    return result;
  }
  const int num_cols = solver->getNumCols();
  const int num_cuts = cuts.sizeRowCuts();
  result.num_cuts = num_cuts;
  result.num_terms = disj->terms.size();
  if (cuts.sizeColCuts() > 0) {
    result.errors.push_back(std::to_string(cuts.sizeColCuts()) + " column cuts are not checked");
  }
  if ((int) disj->common_changed_var.size() != (int) disj->common_changed_bound.size()
      || (int) disj->common_changed_var.size() != (int) disj->common_changed_value.size()) {
    result.errors.push_back("the disjunction's root changes have vectors of different lengths");
    return result;
  }

  // Cuts with a column index out of range cannot be checked
  std::vector<bool> cut_ok(num_cuts, true);
  for (int cut_ind = 0; cut_ind < num_cuts; cut_ind++) {
    const OsiRowCut& cut = cuts.rowCut(cut_ind);
    for (int k = 0; k < cut.row().getNumElements(); k++) {
      const int col = cut.row().getIndices()[k];
      if (col < 0 || col >= num_cols) {
        result.errors.push_back("cut " + std::to_string(cut_ind) + " has column index " + std::to_string(col)
            + " outside [0, " + std::to_string(num_cols) + ")");
        cut_ok[cut_ind] = false;
        break;
      }
    }
  }

  result.min_activity.assign(num_cuts, std::vector<double>(result.num_terms, std::numeric_limits<double>::quiet_NaN()));
  std::vector<double> obj(num_cols, 0.);
  for (int term_ind = 0; term_ind < result.num_terms; term_ind++) {
    const DisjunctiveTerm& term = disj->terms[term_ind];
    if (term.changed_var.size() != term.changed_bound.size() || term.changed_var.size() != term.changed_value.size()) {
      result.errors.push_back("term " + std::to_string(term_ind) + " has changed-bound vectors of different lengths");
      continue;
    }
    std::unique_ptr<OsiSolverInterface> termSolver(getTermSolver(solver, disj, term_ind));

    // First establish whether the term is feasible, with a zero objective (so it cannot be unbounded)
    std::fill(obj.begin(), obj.end(), 0.);
    termSolver->setObjective(obj.data());
    const LPStatus feas_status = solveWithRetry(termSolver.get(), options.lp_time_limit);
    if (feas_status == LPStatus::INFEASIBLE) {
      result.num_terms_infeasible++;
      continue;
    } else if (feas_status != LPStatus::OPTIMAL) {
      result.errors.push_back("term " + std::to_string(term_ind)
          + ": feasibility LP stopped without proof of optimality or infeasibility;" + describeUnsolved(termSolver.get()));
      continue;
    }
    result.num_terms_checked++;

    // Then optimize each cut over the term
    for (int cut_ind = 0; cut_ind < num_cuts; cut_ind++) {
      if (!cut_ok[cut_ind]) { continue; }
      const OsiRowCut& cut = cuts.rowCut(cut_ind);
      for (const bool upper : { false, true }) {
        const double rhs = upper ? cut.ub() : cut.lb();
        if (isInf(rhs)) { continue; }

        // Minimize a x for the lower side, and minimize -a x for the upper side
        std::fill(obj.begin(), obj.end(), 0.);
        const double sign = upper ? -1. : 1.;
        for (int k = 0; k < cut.row().getNumElements(); k++) {
          obj[cut.row().getIndices()[k]] += sign * cut.row().getElements()[k];
        }
        termSolver->setObjective(obj.data());
        const LPStatus status = solveWithRetry(termSolver.get(), options.lp_time_limit);

        double value = 0.;
        if (status == LPStatus::OPTIMAL) {
          value = activity(cut, termSolver->getColSolution());
        } else if (status == LPStatus::UNBOUNDED) {
          value = upper ? CUT_VALIDITY_INF : -CUT_VALIDITY_INF;
        } else {
          result.errors.push_back("cut " + std::to_string(cut_ind) + " term " + std::to_string(term_ind) + ": "
              + (status == LPStatus::INFEASIBLE ? "LP reported infeasible although the term is feasible;"
                                                : "LP stopped without proof of optimality;")
              + describeUnsolved(termSolver.get()));
          continue;
        }

        if (!upper) {
          result.min_activity[cut_ind][term_ind] = value;
        }
        const double tol = cutValidityTolerance(rhs, cutMaxAbsCoeff(cut), options);
        const double scaled_viol = (upper ? (value - rhs) : (rhs - value)) * options.rel_tol / tol; // divided by max(1, |rhs|, ||a||_inf)
        result.max_scaled_violation = std::max(result.max_scaled_violation, scaled_viol);
        const bool violated = upper ? (value > rhs + tol) : (value < rhs - tol);
        if (violated) {
          CutViolation v;
          v.cut_index = cut_ind;
          v.term_index = term_ind;
          v.source = CutViolationSource::TERM;
          v.upper = upper;
          v.value = value;
          v.rhs = rhs;
          v.tol = tol;
          result.violations.push_back(v);
        }
      } // loop over the two sides of the cut
    } // loop over cuts
  } // loop over terms

  if (result.num_terms_checked == 0) {
    result.vacuous = true;
    if (!options.allow_vacuous) {
      result.errors.push_back("vacuous check: no term of the disjunction is feasible ("
          + std::to_string(result.num_terms) + " terms, " + std::to_string(result.num_terms_infeasible) + " proven infeasible)");
    }
  }

  if (options.check_disj_integer_sol && !disj->integer_sol.empty()) {
    checkCutsOnPoint(result.violations, result.errors, cuts, disj->integer_sol.data(), disj->integer_sol.size(),
        CutViolationSource::DISJ_INTEGER_SOL, options);
  }
  return result;
} /* checkCutsOnDisjunction */

std::vector<CutViolation> checkCutsOnSolution(
    const OsiCuts& cuts,
    const std::vector<double>& sol,
    std::vector<std::string>& errors,
    const CutValidityOptions& options) {
  std::vector<CutViolation> violations;
  checkCutsOnPoint(violations, errors, cuts, sol.data(), sol.size(), CutViolationSource::KNOWN_SOLUTION, options);
  return violations;
} /* checkCutsOnSolution */
