/**
 * @file verify.cpp
 * @author A. M. Kazachkov
 * @date 2023-08-04
 *
 * Ported from akazachk/strengthening@2a93eb6 (src/utility/verify.cpp).
 * Changes from there: the common inequalities of a disjunction are part of the row order (CutCertificate.hpp),
 * #getRhsFromCertificate is new, and #checkCutHelper reports a mismatch instead of throwing.
 */
#include "verify.hpp"

#include <cmath> // abs
#include <limits>

// COIN-OR files
#include <CoinPackedMatrix.hpp>
#include <OsiRowCut.hpp>
#include <OsiSolverInterface.hpp>

// Project files
#include "Disjunction.hpp"
#include "utility.hpp"

namespace {
/// Add y * (lower bound if y > 0, upper bound if y < 0) to \p rhs; returns false if that bound is infinite (no finite rhs is implied)
inline bool addBoundTerm(double& rhs, const double y, const double lo, const double up, const double infinity, const double EPS) {
  if (std::abs(y) <= EPS) {
    return true;
  }
  const double bd = (y > 0) ? lo : up;
  if (isInfinity(std::abs(bd), infinity)) {
    return false;
  }
  rhs += y * bd;
  return true;
} /* addBoundTerm */
} // namespace

/// @details Calculate \p alpha = (A^t)^T \p v (where A^t is the constraint matrix of \p term_solver and \p v is the Farkas multiplier).
///
/// In \p term_solver, A^t is the constraint matrix: the first rows of \p v correspond to the rows of A^t; the next n are bounds on the variables.
void getCutFromCertificate(
    /// [out] calculated cut coefficients
    std::vector<double>& alpha,
    /// [in] Farkas multipliers
    const TermCutCertificate& v,
    /// [in] LP solver corresponding to disjunctive term
    const OsiSolverInterface* const term_solver) {
  alpha.clear();
  alpha.resize(term_solver->getNumCols(), 0.0);

  const CoinPackedMatrix* mat = term_solver->getMatrixByCol();
  for (int col = 0; col < term_solver->getNumCols(); col++) {
    const int start = mat->getVectorFirst(col);
    alpha[col] += dotProduct(mat->getVectorSize(col),
        mat->getIndices() + start, mat->getElements() + start, v.data());
    alpha[col] += v[term_solver->getNumRows() + col];
  }
} /* getCutFromCertificate (term_solver) */

/// @details Calculate \p alpha = (A^t)^T \p v (where A^t is the constraint matrix of \p solver combined with the disjunctive rows of term \p term_ind of \p disj, and \p v is the Farkas multiplier).
void getCutFromCertificate(
    /// [out] calculated cut coefficients
    std::vector<double>& alpha,
    /// [in] Farkas multipliers
    const TermCutCertificate& v,
    /// [in] Index of the term being solved
    const int term_ind,
    /// [in] Disjunction from which cut was derived
    const Disjunction* const disj,
    /// [in] original MILP instance
    const OsiSolverInterface* const solver) {
  alpha.clear();
  alpha.resize(solver->getNumCols(), 0.0);

  const DisjunctiveTerm& term = disj->terms[term_ind];
  const CoinPackedMatrix* mat = solver->getMatrixByCol();
  for (int col = 0; col < solver->getNumCols(); col++) {
    const int start = mat->getVectorFirst(col);
    alpha[col] += dotProduct(mat->getVectorSize(col),
        mat->getIndices() + start, mat->getElements() + start, v.data());
  }

  int row = solver->getNumRows();
  // Bound changes common to all terms
  for (int i = 0; i < (int) disj->common_changed_var.size(); i++, row++) {
    const double coeff = (disj->common_changed_bound[i] <= 0) ? 1. : -1.;
    alpha[disj->common_changed_var[i]] += coeff * v[row];
  }
  // Inequalities common to all terms
  for (int i = 0; i < (int) disj->common_ineqs.size(); i++, row++) {
    const CoinPackedVector& constr = disj->common_ineqs[i].row();
    for (int el = 0; el < constr.getNumElements(); el++) {
      alpha[constr.getIndices()[el]] += constr.getElements()[el] * v[row];
    }
  }
  // Bound changes of the term
  for (int i = 0; i < (int) term.changed_var.size(); i++, row++) {
    const double coeff = (term.changed_bound[i] <= 0) ? 1. : -1.;
    alpha[term.changed_var[i]] += coeff * v[row];
  }
  // Inequalities of the term
  for (int i = 0; i < (int) term.ineqs.size(); i++, row++) {
    const CoinPackedVector& constr = term.ineqs[i].row();
    for (int el = 0; el < constr.getNumElements(); el++) {
      alpha[constr.getIndices()[el]] += constr.getElements()[el] * v[row];
    }
  }
  // Column bounds (lb or ub multiplier)
  for (int col = 0; col < solver->getNumCols(); col++) {
    alpha[col] += v[row + col];
  }
} /* getCutFromCertificate (disj, solver) */

/// @details The right-hand side is the dual objective of the certificate:
/// each row multiplier times the row's lower bound (if positive) or upper bound (if negative),
/// plus each column-bound multiplier times the column's lower bound (if positive) or upper bound (if negative).
/// Multipliers with absolute value at most \p EPS are ignored.
/// If a multiplier is on an infinite bound, no right-hand side is implied, and the lowest double is returned.
/// The cut alpha x >= beta is valid for the term if this value is at least beta and the certificate gives alpha.
double getRhsFromCertificate(
    /// [in] Farkas multipliers
    const TermCutCertificate& v,
    /// [in] LP solver corresponding to disjunctive term
    const OsiSolverInterface* const term_solver,
    /// [in] multipliers at most this in absolute value are treated as zero
    const double EPS) {
  const double infinity = term_solver->getInfinity();
  const int num_rows = term_solver->getNumRows();
  double rhs = 0.;
  for (int row = 0; row < num_rows; row++) {
    if (!addBoundTerm(rhs, v[row], term_solver->getRowLower()[row], term_solver->getRowUpper()[row], infinity, EPS)) {
      return std::numeric_limits<double>::lowest();
    }
  }
  for (int col = 0; col < term_solver->getNumCols(); col++) {
    if (!addBoundTerm(rhs, v[num_rows + col], term_solver->getColLower()[col], term_solver->getColUpper()[col], infinity, EPS)) {
      return std::numeric_limits<double>::lowest();
    }
  }
  return rhs;
} /* getRhsFromCertificate (term_solver) */

/// @details As #getRhsFromCertificate(const TermCutCertificate&, const OsiSolverInterface* const, const double),
/// with the rows of \p solver followed by the disjunctive rows of term \p term_ind of \p disj (see CutCertificate.hpp).
double getRhsFromCertificate(
    /// [in] Farkas multipliers
    const TermCutCertificate& v,
    /// [in] Index of the term
    const int term_ind,
    /// [in] Disjunction from which cut was derived
    const Disjunction* const disj,
    /// [in] original MILP instance
    const OsiSolverInterface* const solver,
    /// [in] multipliers at most this in absolute value are treated as zero
    const double EPS) {
  const double infinity = solver->getInfinity();
  const DisjunctiveTerm& term = disj->terms[term_ind];
  double rhs = 0.;
  bool ok = true;
  int row = 0;
  for (; ok && row < solver->getNumRows(); row++) {
    ok = addBoundTerm(rhs, v[row], solver->getRowLower()[row], solver->getRowUpper()[row], infinity, EPS);
  }
  for (int i = 0; ok && i < (int) disj->common_changed_var.size(); i++, row++) {
    const double coeff = (disj->common_changed_bound[i] <= 0) ? 1. : -1.;
    ok = addBoundTerm(rhs, v[row], coeff * disj->common_changed_value[i], infinity, infinity, EPS);
  }
  for (int i = 0; ok && i < (int) disj->common_ineqs.size(); i++, row++) {
    ok = addBoundTerm(rhs, v[row], disj->common_ineqs[i].lb(), disj->common_ineqs[i].ub(), infinity, EPS);
  }
  for (int i = 0; ok && i < (int) term.changed_var.size(); i++, row++) {
    const double coeff = (term.changed_bound[i] <= 0) ? 1. : -1.;
    ok = addBoundTerm(rhs, v[row], coeff * term.changed_value[i], infinity, infinity, EPS);
  }
  for (int i = 0; ok && i < (int) term.ineqs.size(); i++, row++) {
    ok = addBoundTerm(rhs, v[row], term.ineqs[i].lb(), term.ineqs[i].ub(), infinity, EPS);
  }
  for (int col = 0; ok && col < solver->getNumCols(); col++) {
    ok = addBoundTerm(rhs, v[row + col], solver->getColLower()[col], solver->getColUpper()[col], infinity, EPS);
  }
  return ok ? rhs : std::numeric_limits<double>::lowest();
} /* getRhsFromCertificate (disj, solver) */

/// @details If \p disj is given, then assume that \p solver is original MILP instance;
/// otherwise \p solver is the LP solver corresponding to disjunctive term.
void checkCut(
    /// [out] number of errors
    int& num_errors,
    /// [out] total difference between cut coefficients
    double& total_diff,
    /// [in] cut coefficients
    const std::vector<double>& cut_coeff,
    /// [in] Farkas multipliers
    const TermCutCertificate& v,
    /// [in] Index of the term being solved (may be nonsensical if \p solver is term solver already)
    const int term_ind,
    /// [in] Disjunction from which cut was derived (if \p solver is the original MILP instance)
    const Disjunction* const disj,
    /// [in] LP solver corresponding to disjunctive term OR the original MILP instance
    const OsiSolverInterface* const solver,
    /// [in] Value for epsilon
    const double EPS) {
  // Obtain the cut that the certificate yields (should be the same as the original cut)
  std::vector<double> new_coeff(solver->getNumCols());
  if (disj == NULL) {
    getCutFromCertificate(new_coeff, v, solver);
  } else {
    getCutFromCertificate(new_coeff, v, term_ind, disj, solver);
  }

  num_errors = 0;
  total_diff = 0.;
  const double DIFFEPS = 1e-4;
  for (int i = 0; i < solver->getNumCols(); i++) {
    const double val1 = cut_coeff[i];
    const double val2 = new_coeff[i];
    const double violation = val1 - val2;
    if (isVal(violation, 0.0, EPS)) {
      continue;
    }

    // Else, we may have a violation
    // Check absolute and relative violation
    double ratio = 1.;
    if ( (lessThanVal(val1, 0.0, EPS) && greaterThanVal(val2, 0.0, EPS))
        || (lessThanVal(val2, 0.0, EPS) && greaterThanVal(val1, 0.0, EPS)) ) {
      // If one is negative and the other is positive, then can set ratio to infinity
      ratio = 1e100;
    }
    else if (isZero(val1, EPS) && isZero(val2, EPS)) {
      // nothing to do, keep ratio = 1.
      ratio = 1.;
    }
    else if (isZero(val1, EPS) || isZero(val2, EPS)) {
      // ratio is 1 + abs(diff between values, since one of these values is zero)
      ratio = 1. + std::abs(violation);
    }
    else {
      ratio = val1 / val2;
      if (ratio < 1.) {
        ratio = val2 / val1;
      }
    }

    // Absolute violation > DIFFEPS and more than 3% difference in ratio leads to an error
    if (!isVal(violation, 0.0, DIFFEPS) && greaterThanVal(ratio, 1.03)) {
#ifdef TRACE
      warning_msg(warnstring,
        "Discrepancy with coefficient %d: cut: %g\tcalc: %g\tdiff: %g\n",
        i, cut_coeff[i], new_coeff[i], violation);
#endif
      num_errors++;
      total_diff += std::abs(violation);
    }
  } // loop over columns
} /* checkCut */

/// @details Run #checkCut and print num errors
///
/// This is a wrapper for #checkCut that creates num_errors and total_diff variables and prints the number of errors.
/// A small total difference (at most 1e-3) gives a warning; a larger one gives an error message
/// (written to \p logfile) and sets \p should_continue to false, if given.
/// (In akazachk/strengthening this throws; here the caller decides.)
///
/// @return Number of errors
int checkCutHelper(
    /// [in] cut coefficients
    const std::vector<double>& cut_coeff,
    /// [in] Farkas multipliers
    const TermCutCertificate& v,
    /// [in] Index of the term being solved (may be nonsensical if \p solver is term solver already)
    const int term_ind,
    /// [in] Disjunction from which cut was derived (if \p term_solver is the original MILP instance)
    const Disjunction* const disj,
    /// [in] LP solver corresponding to disjunctive term OR the original MILP instance
    const OsiSolverInterface* const solver,
    /// [in] Log file
    FILE* const logfile,
    /// [out] (optional) whether the differences are small enough to go on
    bool* const should_continue) {
  if (should_continue) { *should_continue = true; }
  if (disj && !disj->terms[term_ind].is_feasible) {
    warning_msg(warnstring,
        "checkCutHelper: Term %d is infeasible, so we will not check the cut.\n",
        term_ind);
    return 0;
  }

  int num_errors = 0;
  double total_diff = 0;
  const double EPS = 1e-7;
  checkCut(num_errors, total_diff, cut_coeff, v, term_ind, disj, solver, EPS);

  if (num_errors > 0) {
    const double DIFFEPS = 1e-3;
    const bool small_diff = isZero(total_diff, DIFFEPS);
    if (small_diff) {
      warning_msg(warnstring,
          "checkCutHelper: Number of differences between true and calculated cuts: %d. Total difference: %g. Small enough difference that we will try to continue, but beware of numerical issues.\n",
          num_errors, total_diff);
    } else {
      error_msg(errorstring,
          "checkCutHelper: Number of differences between true and calculated cuts: %d. Total difference: %g.\n",
          num_errors, total_diff);
      writeErrorToLog(errorstring, logfile);
      if (should_continue) { *should_continue = false; }
    }
  } // num_errors > 0

  return num_errors;
} /* checkCutHelper */
