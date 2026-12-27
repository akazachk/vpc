/**
 * @file strengthen.cpp
 * @author A. M. Kazachkov
 * @date 2019-11-18
 *
 * Ported from akazachk/strengthening@2a93eb6 (src/cut/strengthen.cpp).
 * Changes from there:
 * - #getCertificateForTerm builds the term's LP itself (#getTermSolverForCertificate) and adds the changes common to all terms
 *   (Disjunction::common_changed_var and Disjunction::common_ineqs) before the term's own changes, in the row order of CutCertificate.hpp;
 *   in akazachk/strengthening it left the common changes out and so exited without computing anything.
 * - Without USE_EIGEN, #getCertificate reads the certificate from the dual solution of the term LP minimizing the cut
 *   (row prices and reduced costs), instead of throwing; with USE_EIGEN it solves the linear system on the optimal basis as before.
 * - Failures are returned as a #CertificateStatus (or a count of 0 strengthened coefficients) instead of exiting.
 * - Strengthening uses only the terms with a certificate (feasible terms; an infeasible term can be left out of the disjunction),
 *   refuses disjunctions with inequalities (the original handled only bound changes, but indexed as if inequalities were bounds),
 *   and indexes the bound multipliers the same way everywhere.
 * - Not ported: strengthenCutS (OsiCuts version), getCertificateTrivial (empty), BalJer79_Algorithm2 (unfinished).
 */
#include "strengthen.hpp"

#include <algorithm> // max
#include <cmath> // abs, ceil, floor, round
#include <limits>

// COIN-OR files
#include <CoinWarmStartBasis.hpp>
#include <OsiCuts.hpp>
#include <OsiRowCut.hpp>
#include <OsiSolverInterface.hpp>
#ifdef USE_CBC
#include <CbcModel.hpp>
#endif

// Project files
#include "Disjunction.hpp"
#include "SolverHelper.hpp" // checkSolverOptimality, isBasicVar, setLPSolverParameters, setIPSolverParameters, addToObjectiveFromPackedVector
#include "SolverInterface.hpp"
#include "utility.hpp"
#include "verify.hpp"

#ifdef USE_EIGEN
#include "eigen.hpp"
#endif

namespace {
/// Tolerance below which a bound multiplier u^t_k of the "wrong" sign for \p mult is treated as zero
const double BOUND_MULT_EPS = 1e-7;

/**
 * Right-hand side -u^t_k (after complementing by \p mult) of the row of term t in the monoidal IP.
 * A term whose multiplier is on the other bound (u^t_k < 0 when mult > 0, u^t_k > 0 when mult < 0)
 * gets 0: the coefficient may not move in the direction that would need that bound, so that term allows no change.
 * Multipliers of the right sign within #BOUND_MULT_EPS of zero are treated as zero too (as the sign test in the callers does).
 */
inline double monoidRowLB(const double utk, const double mult) {
  const double u = mult * utk; // >= 0 when the multiplier is on the bound in effect
  return (u <= BOUND_MULT_EPS) ? 0. : -u;
} /* monoidRowLB */

/// Bound of integer variable \p var used for translating (lower) or complementing (upper): rounded to an integer,
/// so that x_k - bound is integer for integer x_k (the monoid argument needs that)
inline double integerBound(const OsiSolverInterface* const solver, const int var, const bool upper) {
  const double bd = upper ? solver->getColUpper()[var] : solver->getColLower()[var];
  if (isInfinity(std::abs(bd), solver->getInfinity())) {
    return bd;
  }
  return upper ? std::floor(bd + 1e-7) : std::ceil(bd - 1e-7);
} /* integerBound */
} // namespace

std::string certificateStatusName(const CertificateStatus status) {
  switch (status) {
    case CertificateStatus::SUCCESS: return "SUCCESS";
    case CertificateStatus::TERM_INFEASIBLE: return "TERM_INFEASIBLE";
    case CertificateStatus::TERM_NOT_SOLVED: return "TERM_NOT_SOLVED";
    case CertificateStatus::CUT_NOT_VALID: return "CUT_NOT_VALID";
    case CertificateStatus::CERTIFICATE_MISMATCH: return "CERTIFICATE_MISMATCH";
    default: return "UNKNOWN";
  }
} /* certificateStatusName */

int getNumDisjunctiveRows(const Disjunction* const disj, const int term_ind) {
  const DisjunctiveTerm& term = disj->terms[term_ind];
  return (int) (disj->common_changed_var.size() + disj->common_ineqs.size()
      + term.changed_var.size() + term.ineqs.size());
} /* getNumDisjunctiveRows */

int getBoundMultiplierIndex(const Disjunction* const disj, const int term_ind, const int num_rows, const int col) {
  return num_rows + getNumDisjunctiveRows(disj, term_ind) + col;
} /* getBoundMultiplierIndex */

/**
 * @details The term LP is a copy of \p solver with these rows added, in this order (see CutCertificate.hpp):
 * the bound changes common to all terms, the inequalities common to all terms, the term's bound changes, and the term's inequalities.
 * Bound changes are added as rows x_j >= val or -x_j >= -val rather than as changed bounds, so that each has its own multiplier.
 * The LP is solved with the objective of \p solver; if the term records its objective value,
 * a mismatch of more than 3% (as in Disjunction::getSolverForTerm) is reported as a warning.
 *
 * On #CertificateStatus::SUCCESS, \p termSolver is a new solver that the caller deletes; otherwise it is nullptr.
 *
 * With \p ws, the LP is warm-started from that basis; it must have the rows of the term LP (as DisjunctiveTerm::basis_extended does
 * when Disjunction::common_ineqs is empty; the solver is not asked to check that). If the solver rejects the basis,
 * a warning is printed and the LP is solved without it (Clp accepts any CoinWarmStartBasis, also one of another size).
 * With \p ignore_feasible_flag, a term flagged infeasible (DisjunctiveTerm::is_feasible) is solved too, and the status comes from the solve;
 * the term's recorded objective value is then not compared, since it may be stale (e.g., on a recycled disjunction).
 */
CertificateStatus getTermSolverForCertificate(
    /// [out] solver for the term (nullptr unless the status is SUCCESS)
    OsiSolverInterface*& termSolver,
    /// [in] disjunction
    const Disjunction* const disj,
    /// [in] term index
    const int term_ind,
    /// [in] original solver
    const OsiSolverInterface* const solver,
    /// [in] tolerance for comparing the term's objective value with the stored one
    const double DIFFEPS,
    /// [in] logfile for error printing
    FILE* logfile,
    /// [in] warm start for the term LP (nullptr: none)
    const CoinWarmStart* const ws,
    /// [in] solve the term even if it is flagged infeasible
    const bool ignore_feasible_flag) {
  termSolver = nullptr;
  const DisjunctiveTerm& term = disj->terms[term_ind];
  if (!term.is_feasible && !ignore_feasible_flag) {
    return CertificateStatus::TERM_INFEASIBLE;
  }

  OsiSolverInterface* si = solver->clone();
  const double infinity = si->getInfinity();

  // Bound changes common to all terms
  for (int i = 0; i < (int) disj->common_changed_var.size(); i++) {
    const int col = disj->common_changed_var[i];
    const double coeff = (disj->common_changed_bound[i] <= 0) ? 1. : -1.;
    si->addRow(1, &col, &coeff, coeff * disj->common_changed_value[i], infinity);
  }
  // Inequalities common to all terms
  for (int i = 0; i < (int) disj->common_ineqs.size(); i++) {
    const OsiRowCut& cut = disj->common_ineqs[i];
    si->addRow(cut.row(), cut.lb(), cut.ub());
  }
  // Bound changes of the term
  for (int i = 0; i < (int) term.changed_var.size(); i++) {
    const int col = term.changed_var[i];
    const double coeff = (term.changed_bound[i] <= 0) ? 1. : -1.;
    si->addRow(1, &col, &coeff, coeff * term.changed_value[i], infinity);
  }
  // Inequalities of the term
  for (int i = 0; i < (int) term.ineqs.size(); i++) {
    const OsiRowCut& cut = term.ineqs[i];
    si->addRow(cut.row(), cut.lb(), cut.ub());
  }

  if (ws && !si->setWarmStart(ws)) {
    warning_msg(warnstring,
        "getTermSolverForCertificate: warm start not accepted for term %d/%d; solving without it.\n",
        term_ind + 1, (int) disj->terms.size());
  }
  si->resolve();
  checkSolverOptimality(si, false);
  if (!si->isProvenOptimal()) {
    const CertificateStatus status = si->isProvenPrimalInfeasible()
        ? CertificateStatus::TERM_INFEASIBLE : CertificateStatus::TERM_NOT_SOLVED;
    if (status == CertificateStatus::TERM_NOT_SOLVED) {
      warning_msg(warnstring,
          "getTermSolverForCertificate: LP of term %d/%d stopped without proof of optimality or infeasibility.\n",
          term_ind + 1, (int) disj->terms.size());
    }
    delete si;
    return status;
  }

  // Check against objective value, if recorded (and not possibly stale)
  if (!ignore_feasible_flag && !isInfinity(std::abs(term.obj)) && !isVal(si->getObjValue(), term.obj, DIFFEPS)) {
    const double ratio = objectiveMismatchRatio(si->getObjValue(), term.obj, DIFFEPS);
    if (greaterThanVal(ratio, 1.03)) {
      warning_msg(warnstring,
          "getTermSolverForCertificate: Objective at term %d/%d is %s; the disjunction recorded %s.\n",
          term_ind + 1, (int) disj->terms.size(),
          stringValue(si->getObjValue(), "%1.6f").c_str(), stringValue(term.obj, "%1.6f").c_str());
    }
  }

  termSolver = si;
  return CertificateStatus::SUCCESS;
} /* getTermSolverForCertificate */

/// @details Given problem is (with A an [m x n] matrix)
///   Ax - s = b
///   x >= 0
///   s >= 0.
/// Suppose the basis is B (m columns); note that some of these might be slack variables.
/// Denote by N the remaining n columns (the cobasis).
///
/// If solver is proven optimal, and the cut is valid for the basis cone,
/// then it suffices to take the inverse of the optimal basis.
/// In particular, we want alpha^T = v^T A.
///
/// Note that alpha is n-dimensional, v is m-dimensional.
/// The components of v corresponding to rows in which the slack is basic will be 0.
///
/// With USE_EIGEN, v is the solution of the linear system on the nonbasic rows and columns (see #calculateCertificateEigen).
/// Without it (or if that fails), v is the dual solution of the LP min { alpha x : x in term }:
/// the row prices y and reduced costs d = alpha - A^T y, so alpha = A^T y + d holds by construction,
/// and LP duality gives y >= 0 on >= rows, y <= 0 on <= rows, d >= 0 at lower bounds, d <= 0 at upper bounds.
/// For the same optimal basis the two agree.
/// Multipliers whose sign does not fit their row or column bound, and that are within the dual feasibility tolerance (1e-7), are set to zero.
///
/// The objective and objective sense of \p term_solver are changed (to minimizing the cut).
/// The certificate is checked with #checkCutHelper and must give every cut coefficient within 1e-6 * max(1, max |coeff|);
/// if \p rhs is given, the right-hand side it implies (#getRhsFromCertificate) must be at least rhs - 1e-6 * max(1, |rhs|).
/// On failure \p v is cleared.
/// With \p basis, it gets the optimal basis of the LP minimizing the cut, which determined the certificate, on SUCCESS (and is reset otherwise).
CertificateStatus getCertificate(
    /// [out] Farkas multipliers (vector of length m + n, where m and n are the numbers of rows and columns of \p term_solver)
    TermCutCertificate& v,
    /// [in] number of nonzero cut coefficients
    const int num_elem,
    /// [in] indices of nonzero cut coefficients
    const int* const ind,
    /// [in] nonzero cut coefficients
    const double* const coeff,
    /// [in] LP solver corresponding to disjunctive term
    OsiSolverInterface* const term_solver,
    /// [in] logfile for error printing
    FILE* logfile,
    /// [in] cut right-hand side (cut is alpha x >= rhs); if not minus infinity, the certificate must imply it
    const double rhs,
    /// [out] (optional) the basis that determined the certificate
    std::shared_ptr<CoinWarmStartBasis>* const basis) {
  v.clear();
  if (basis) {
    basis->reset();
  }
  const int num_rows = term_solver->getNumRows();
  const int num_cols = term_solver->getNumCols();

  // Get dense cut coefficients so that we can set the objective vector
  std::vector<double> cut_coeff(num_cols, 0.0);
  for (int i = 0; i < num_elem; i++) {
    cut_coeff[ind[i]] = coeff[i];
  }
  term_solver->setObjSense(1.0);
  term_solver->setObjective(cut_coeff.data());
  term_solver->resolve();
  checkSolverOptimality(term_solver, false);

  if (!term_solver->isProvenOptimal()) {
    if (term_solver->isProvenPrimalInfeasible()) {
      return CertificateStatus::TERM_INFEASIBLE;
    }
    if (term_solver->isProvenDualInfeasible()) {
      return CertificateStatus::CUT_NOT_VALID;
    }
    return CertificateStatus::TERM_NOT_SOLVED;
  }

  v.resize(num_rows + num_cols, 0.0);
  bool calculated = false;

#ifdef USE_EIGEN
  term_solver->enableFactorization();
  // Collect nonbasic variables
  std::vector<int> rows, cols;
  for (int var = 0; var < num_cols + num_rows; var++) {
    if (!isBasicVar(term_solver, var)) {
      if (var < num_cols) {
        cols.push_back(var);
      } else {
        rows.push_back(var - num_cols);
      }
    }
  }
  calculated = calculateCertificateEigen(v, num_elem, ind, coeff, term_solver, rows, cols, logfile);
  term_solver->disableFactorization();
  if (!calculated) {
    warning_msg(warnstring, "getCertificate: Eigen could not compute the certificate; using the dual solution instead.\n");
    v.assign(num_rows + num_cols, 0.0);
  }
#endif // USE_EIGEN

  if (!calculated) {
    const double* rowPrice = term_solver->getRowPrice();
    const double* redCost = term_solver->getReducedCost();
    for (int row = 0; row < num_rows; row++) {
      v[row] = rowPrice[row];
    }
    for (int col = 0; col < num_cols; col++) {
      v[num_rows + col] = redCost[col];
    }
  }

  // Zero out tiny multipliers of the wrong sign for their bound (e.g., a negative multiplier on a row with no upper bound)
  const double DUAL_TOL = 1e-7;
  const double infinity = term_solver->getInfinity();
  auto clean = [&](double& y, const double lo, const double up) {
    if (y > 0 && isInfinity(-lo, infinity) && y <= DUAL_TOL) { y = 0.; }
    if (y < 0 && isInfinity(up, infinity) && -y <= DUAL_TOL) { y = 0.; }
  };
  for (int row = 0; row < num_rows; row++) {
    clean(v[row], term_solver->getRowLower()[row], term_solver->getRowUpper()[row]);
  }
  for (int col = 0; col < num_cols; col++) {
    clean(v[num_rows + col], term_solver->getColLower()[col], term_solver->getColUpper()[col]);
  }

  // Verify certificate results in same cut:
  // the report of #checkCutHelper (which tolerates small differences), then every coefficient within 1e-6 * max(1, max |coeff|)
  bool should_continue = true;
  checkCutHelper(cut_coeff, v, -1, NULL, term_solver, logfile, &should_continue);
  if (should_continue) {
    std::vector<double> alpha;
    getCutFromCertificate(alpha, v, term_solver);
    double max_abs = 1., max_diff = 0.;
    for (int col = 0; col < num_cols; col++) {
      max_abs = std::max(max_abs, std::abs(cut_coeff[col]));
      max_diff = std::max(max_diff, std::abs(alpha[col] - cut_coeff[col]));
    }
    if (max_diff > 1e-6 * max_abs) {
      warning_msg(warnstring,
          "getCertificate: certificate gives coefficients that differ from the cut's by up to %g.\n", max_diff);
      should_continue = false;
    }
  }
  if (!should_continue) {
    v.clear();
    return CertificateStatus::CERTIFICATE_MISMATCH;
  }

  // Verify the certificate implies the cut's right-hand side, if given
  if (!isInfinity(-rhs)) {
    const double cert_rhs = getRhsFromCertificate(v, term_solver);
    if (cert_rhs < rhs - 1e-6 * std::max(1., std::abs(rhs))) {
      warning_msg(warnstring,
          "getCertificate: certificate implies right-hand side %.10g, below the cut's %.10g.\n", cert_rhs, rhs);
      v.clear();
      return CertificateStatus::CUT_NOT_VALID;
    }
  }
  if (basis) {
    CoinWarmStart* const ws = term_solver->getWarmStart();
    CoinWarmStartBasis* const ws_basis = dynamic_cast<CoinWarmStartBasis*>(ws);
    if (ws_basis) {
      basis->reset(ws_basis);
    } else {
      delete ws;
    }
  }
  return CertificateStatus::SUCCESS;
} /* getCertificate */

/// @details Builds the term's LP with #getTermSolverForCertificate (which adds the changes common to all terms, then the term's own)
/// and calls #getCertificate on it. The certificate is laid out as in CutCertificate.hpp.
CertificateStatus getCertificateForTerm(
    /// [out] Farkas multipliers
    TermCutCertificate& v,
    /// [in] number of nonzero cut coefficients
    const int num_elem,
    /// [in] indices of nonzero cut coefficients
    const int* const ind,
    /// [in] nonzero cut coefficients
    const double* const coeff,
    /// [in] original solver
    const OsiSolverInterface* const solver,
    /// [in] disjunction
    const Disjunction* const disj,
    /// [in] term index
    const int term_ind,
    /// [in] tolerance for reconstructing disjunctive term solution
    const double DIFFEPS,
    /// [in] logfile for error printing
    FILE* logfile,
    /// [in] cut right-hand side (cut is alpha x >= rhs); if not minus infinity, the certificate must imply it
    const double rhs) {
  v.clear();
  OsiSolverInterface* termSolver = nullptr;
  const CertificateStatus status = getTermSolverForCertificate(termSolver, disj, term_ind, solver, DIFFEPS, logfile);
  if (status != CertificateStatus::SUCCESS) {
    return status;
  }
  const CertificateStatus cert_status = getCertificate(v, num_elem, ind, coeff, termSolver, logfile, rhs);
  delete termSolver;
  return cert_status;
} /* getCertificateForTerm */

/// @details One term LP is built per term (with #getTermSolverForCertificate) and reused for every cut.
/// \p v is resized to [cut][term]; the certificate of a pair whose status is not SUCCESS is empty.
/// With \p bases, it is resized the same way and gets the basis that determined each certificate (null where there is none).
/// @return Number of (cut, term) pairs with a certificate
int getCertificatesForCuts(
    /// [out] certificates, [cut][term][multiplier]
    std::vector<CutCertificate>& v,
    /// [out] status, [cut][term]
    std::vector<std::vector<CertificateStatus> >& status,
    /// [in] cuts (alpha x >= beta)
    const OsiCuts& cuts,
    /// [in] disjunction from which the cuts were generated
    const Disjunction* const disj,
    /// [in] solver on which the cuts were generated
    const OsiSolverInterface* const solver,
    /// [in] tolerance for comparing each term's objective value with the stored one
    const double DIFFEPS,
    /// [in] logfile for error printing
    FILE* logfile,
    /// [out] (optional) basis that determined each certificate, [cut][term]
    std::vector<std::vector<std::shared_ptr<CoinWarmStartBasis> > >* const bases) {
  const int num_cuts = cuts.sizeRowCuts();
  const int num_terms = disj ? (int) disj->terms.size() : 0;
  v.assign(num_cuts, CutCertificate(num_terms));
  if (bases) {
    bases->assign(num_cuts, std::vector<std::shared_ptr<CoinWarmStartBasis> >(num_terms));
  }
  status.assign(num_cuts, std::vector<CertificateStatus>(num_terms, CertificateStatus::TERM_NOT_SOLVED));

  int num_certificates = 0;
  for (int term_ind = 0; term_ind < num_terms; term_ind++) {
    OsiSolverInterface* termSolver = nullptr;
    const CertificateStatus term_status = getTermSolverForCertificate(termSolver, disj, term_ind, solver, DIFFEPS, logfile);
    if (term_status != CertificateStatus::SUCCESS) {
      for (int cut_ind = 0; cut_ind < num_cuts; cut_ind++) {
        status[cut_ind][term_ind] = term_status;
      }
      continue;
    }
    for (int cut_ind = 0; cut_ind < num_cuts; cut_ind++) {
      const CoinPackedVector& lhs = cuts.rowCutPtr(cut_ind)->row();
      status[cut_ind][term_ind] = getCertificate(v[cut_ind][term_ind],
          lhs.getNumElements(), lhs.getIndices(), lhs.getElements(), termSolver, logfile, cuts.rowCutPtr(cut_ind)->lb(),
          bases ? &((*bases)[cut_ind][term_ind]) : nullptr);
      if (status[cut_ind][term_ind] == CertificateStatus::SUCCESS) {
        num_certificates++;
      } else {
        v[cut_ind][term_ind].clear();
      }
    }
    delete termSolver;
  } // loop over terms
  return num_certificates;
} /* getCertificatesForCuts */

/// @details The cut is alpha_t = (rows and column bounds)^T \p v and beta_t = the right-hand side that \p v implies,
/// on the rows and bounds of \p solver and the disjunctive rows of term \p term_ind of \p disj (#getCutFromCertificate and #getRhsFromCertificate in verify.hpp).
/// This is the cut of Definition 8 / Theorem 1 of the parametric disjunctive inequalities: valid for the term on the current instance,
/// with no LP solved, as long as \p solver has the rows and columns the certificate was computed for.
/// @return False, with \p alpha_t cleared and \p beta_t the lowest double, if \p v is empty or does not have the length of a certificate of this term
///         (#getBoundMultiplierIndex for column n); also false if \p v has a nonzero multiplier on an infinite bound
///         (then \p alpha_t is set but \p beta_t is the lowest double: the term has no usable cut)
bool applyCertificate(
    /// [out] cut coefficients (dense, one per column of \p solver)
    std::vector<double>& alpha_t,
    /// [out] cut right-hand side
    double& beta_t,
    /// [in] Farkas multipliers of term \p term_ind, laid out as in CutCertificate.hpp
    const TermCutCertificate& v,
    /// [in] term index
    const int term_ind,
    /// [in] disjunction
    const Disjunction* const disj,
    /// [in] solver (the current instance)
    const OsiSolverInterface* const solver) {
  alpha_t.clear();
  beta_t = std::numeric_limits<double>::lowest();
  const int len = getBoundMultiplierIndex(disj, term_ind, solver->getNumRows(), solver->getNumCols());
  if (v.empty() || (int) v.size() != len) {
    return false;
  }
  getCutFromCertificate(alpha_t, v, term_ind, disj, solver);
  beta_t = getRhsFromCertificate(v, term_ind, disj, solver);
  return beta_t != std::numeric_limits<double>::lowest();
} /* applyCertificate */

namespace {
/// Bounds of one column in one term: the tightest of the column's bound in the solver and the disjunction's bound changes (common and the term's),
/// with the index, in a certificate of the term, of the multiplier that carries each bound
struct TermColumnBounds {
  double lb, ub; ///< tightest lower and upper bound (possibly infinite)
  int lb_ind, ub_ind; ///< index of the multiplier: a disjunctive row (bound change) or the column-bound entry
  bool lb_is_row, ub_is_row; ///< whether the bound comes from a disjunctive row (a row x_j >= val or -x_j >= -val) rather than the column bound
}; /* TermColumnBounds */

/// The bounds of every column in term \p term_ind (see #TermColumnBounds); the inequalities of the disjunction (Disjunction::common_ineqs,
/// DisjunctiveTerm::ineqs) are not used
std::vector<TermColumnBounds> getTermColumnBounds(const Disjunction* const disj, const int term_ind, const OsiSolverInterface* const solver) {
  const int num_rows = solver->getNumRows();
  const int num_cols = solver->getNumCols();
  std::vector<TermColumnBounds> bds(num_cols);
  for (int col = 0; col < num_cols; col++) {
    bds[col].lb = solver->getColLower()[col];
    bds[col].ub = solver->getColUpper()[col];
    bds[col].lb_ind = bds[col].ub_ind = getBoundMultiplierIndex(disj, term_ind, num_rows, col);
    bds[col].lb_is_row = bds[col].ub_is_row = false;
  }
  auto apply = [&](const int col, const int bound, const double val, const int row) {
    if (bound <= 0) {
      if (val >= bds[col].lb) { bds[col].lb = val; bds[col].lb_ind = row; bds[col].lb_is_row = true; }
    } else {
      if (val <= bds[col].ub) { bds[col].ub = val; bds[col].ub_ind = row; bds[col].ub_is_row = true; }
    }
  };
  int row = num_rows;
  for (int i = 0; i < (int) disj->common_changed_var.size(); i++, row++) {
    apply(disj->common_changed_var[i], disj->common_changed_bound[i], disj->common_changed_value[i], row);
  }
  row += disj->common_ineqs.size();
  const DisjunctiveTerm& term = disj->terms[term_ind];
  for (int i = 0; i < (int) term.changed_var.size(); i++, row++) {
    apply(term.changed_var[i], term.changed_bound[i], term.changed_value[i], row);
  }
  return bds;
} /* getTermColumnBounds */
} // namespace

/**
 * @details Each kept term t has a cut alpha^t x >= beta^t valid for it (from #applyCertificate, or from a new certificate),
 * with certificate v^t; an empty v^t stands for the zero placeholder 0 x >= 0 (whatever \p alpha_t and \p beta_t hold for t).
 * The combined cut alpha x >= beta is valid for every kept term:
 * - on a column j where every alpha^t_j is the same, alpha_j is that value;
 * - otherwise alpha_j = max_t alpha^t_j if every term t with alpha^t_j < alpha_j has a finite lower bound l^t_j on x_j,
 *   the tightest of the column's lower bound and the disjunction's bound changes on j (common and the term's);
 * - otherwise (the "mirror") alpha_j = min_t alpha^t_j if every term t with alpha^t_j > alpha_j has a finite upper bound u^t_j;
 * - otherwise there is no such cut, and the function returns false.
 *
 * Then beta = min_t [ beta^t + sum_j (alpha_j - alpha^t_j) b^t_j ], with b^t_j = l^t_j on columns of the first kind and u^t_j on mirror columns:
 * for x in term t, alpha x = alpha^t x + sum_j (alpha_j - alpha^t_j) x_j >= beta^t + sum_j (alpha_j - alpha^t_j) b^t_j.
 * This does not need x >= 0, unlike the componentwise max of the coefficients with the min of the right-hand sides (spkelle2/pdc);
 * on columns with every l^t_j >= 0 its beta is at least that rule's.
 *
 * The certificate of the combined cut for term t, v_comb[t], is v^t (all zeros, of the full length, for the placeholder)
 * plus alpha_j - alpha^t_j on the multiplier of the bound l^t_j (or u^t_j on mirror columns) that the term uses:
 * the bound-change row of the disjunction that gives it, or the column bound.
 * It has the length P10 expects (#getBoundMultiplierIndex for column n), and the right-hand side it implies (#getRhsFromCertificate) is at least beta.
 *
 * The cut of term t is taken as given: \p alpha_t and \p beta_t should be what \p v_t gives (#applyCertificate),
 * or the combined certificates may imply a right-hand side slightly below \p beta.
 * Coefficients are compared exactly. Coefficients that differ only by round-off between terms (e.g., rebuilt from different certificates)
 * count as different, so on a column with an infinite bound such noise can make the function use the mirror, or return false on a free column;
 * a caller that wants a tolerance rounds the alpha^t first.
 *
 * @return False (with \p alpha and \p v_comb cleared and \p beta the lowest double) if \p kept_terms is empty,
 *         if a kept term's certificate does not have the length of a certificate of that term,
 *         if a kept term with a certificate has no right-hand side (\p beta_t is the lowest double) or coefficients of the wrong length,
 *         or if a column has neither the bounds needed for the max nor those needed for the mirror min
 */
bool combineTermCuts(
    /// [out] coefficients of the combined cut (dense, one per column of \p solver)
    std::vector<double>& alpha,
    /// [out] right-hand side of the combined cut
    double& beta,
    /// [out] certificate of the combined cut for each term, [term][multiplier]; empty for terms not kept
    std::vector<TermCutCertificate>& v_comb,
    /// [in] coefficients of each term's cut, [term][column] (read only for kept terms with a nonempty certificate)
    const std::vector<std::vector<double> >& alpha_t,
    /// [in] right-hand side of each term's cut, [term] (read only for kept terms with a nonempty certificate)
    const std::vector<double>& beta_t,
    /// [in] certificate of each term's cut, [term][multiplier]; empty for the zero placeholder
    const std::vector<TermCutCertificate>& v_t,
    /// [in] indices of the terms to combine (e.g., the terms feasible on the current instance and not pruned by a primal bound)
    const std::vector<int>& kept_terms,
    /// [in] disjunction
    const Disjunction* const disj,
    /// [in] solver (the current instance)
    const OsiSolverInterface* const solver,
    /// [out] (optional) number of columns that use the mirror (upper bounds)
    int* const num_mirror_cols) {
  const int num_rows = solver->getNumRows();
  const int num_cols = solver->getNumCols();
  const int num_terms = disj->terms.size();
  const double infinity = solver->getInfinity();
  alpha.clear();
  beta = std::numeric_limits<double>::lowest();
  v_comb.assign(num_terms, TermCutCertificate());
  if (num_mirror_cols) {
    *num_mirror_cols = 0;
  }
  auto fail = [&]() { alpha.clear(); v_comb.assign(num_terms, TermCutCertificate()); beta = std::numeric_limits<double>::lowest(); return false; };
  if (kept_terms.empty()) {
    return fail();
  }

  // Each kept term's cut (the placeholder is 0 x >= 0) and bounds
  const int num_kept = kept_terms.size();
  std::vector<std::vector<double> > a(num_kept);
  std::vector<double> b(num_kept, 0.);
  std::vector<std::vector<TermColumnBounds> > bds(num_kept);
  for (int k = 0; k < num_kept; k++) {
    const int t = kept_terms[k];
    if (t < 0 || t >= num_terms || t >= (int) v_t.size()) {
      return fail();
    }
    const int len = getBoundMultiplierIndex(disj, t, num_rows, num_cols);
    if (v_t[t].empty()) {
      a[k].assign(num_cols, 0.);
    } else {
      if ((int) v_t[t].size() != len || t >= (int) alpha_t.size() || (int) alpha_t[t].size() != num_cols
          || t >= (int) beta_t.size() || beta_t[t] == std::numeric_limits<double>::lowest()) {
        return fail();
      }
      a[k] = alpha_t[t];
      b[k] = beta_t[t];
    }
    bds[k] = getTermColumnBounds(disj, t, solver);
  }

  // Coefficients: max with the terms' lower bounds, else the mirror min with their upper bounds
  alpha.assign(num_cols, 0.);
  std::vector<int> side(num_cols, 0); // 0: all equal; 1: max (lower bounds); -1: min (upper bounds)
  for (int col = 0; col < num_cols; col++) {
    double mx = a[0][col], mn = a[0][col];
    for (int k = 1; k < num_kept; k++) {
      mx = std::max(mx, a[k][col]);
      mn = std::min(mn, a[k][col]);
    }
    if (mx == mn) {
      alpha[col] = mx;
      continue;
    }
    bool lower_ok = true, upper_ok = true;
    for (int k = 0; k < num_kept; k++) {
      if (a[k][col] < mx && isInfinity(-bds[k][col].lb, infinity)) { lower_ok = false; }
      if (a[k][col] > mn && isInfinity(bds[k][col].ub, infinity)) { upper_ok = false; }
    }
    if (lower_ok) {
      alpha[col] = mx;
      side[col] = 1;
    } else if (upper_ok) {
      alpha[col] = mn;
      side[col] = -1;
      if (num_mirror_cols) {
        (*num_mirror_cols)++;
      }
    } else {
      return fail();
    }
  } // loop over columns

  // Right-hand side and the certificate of the combined cut for each kept term
  beta = std::numeric_limits<double>::max();
  for (int k = 0; k < num_kept; k++) {
    const int t = kept_terms[k];
    TermCutCertificate& v = v_comb[t];
    v = v_t[t].empty() ? TermCutCertificate(getBoundMultiplierIndex(disj, t, num_rows, num_cols), 0.) : v_t[t];
    double term_rhs = b[k];
    for (int col = 0; col < num_cols; col++) {
      const double d = alpha[col] - a[k][col];
      if (side[col] == 0 || d == 0.) {
        continue;
      }
      const TermColumnBounds& bd = bds[k][col];
      if (side[col] == 1) { // d > 0, on the lower bound: a row x_j >= l (multiplier d) or the column bound (multiplier d > 0)
        term_rhs += d * bd.lb;
        v[bd.lb_ind] += d;
      } else { // d < 0, on the upper bound: a row -x_j >= -u (multiplier -d > 0) or the column bound (multiplier d < 0)
        term_rhs += d * bd.ub;
        v[bd.ub_ind] += bd.ub_is_row ? -d : d;
      }
    }
    beta = std::min(beta, term_rhs);
  } // loop over kept terms
  return true;
} /* combineTermCuts */

/**
 * @details Required:
 * (1) original cut
 * (2) disjunction for which the cut is valid
 * (3) Farkas certificate for the cut for this disjunction, laid out as in CutCertificate.hpp:
 *      the first m entries correspond to the original constraint matrix,
 *      the next m_t entries to the disjunctive term inequalities,
 *      the last n entries to bounds on the variables,
 * (4) globally valid lower bounds on the disjunctive term inequalities
 *
 * With those, the strengthening requires finding values m_1,...,m_T (integers with sum at least 0)
 *  str_coeff[k] = coeff[k] + min_m max_t { -u^t_k + u^t_0 (D^t_0 - \ell^t) m_t }
 *
 * Only terms with a certificate are used: an infeasible term (with no certificate) contains no point of the LP relaxation,
 * so leaving it out keeps a valid disjunction. A feasible term with no certificate means nothing can be strengthened.
 * Only disjunctions given by bound changes are handled (as in akazachk/strengthening); with inequalities, nothing is strengthened.
 *
 * If \p ip_solution is given and strengthening a coefficient would make the cut remove it,
 * an error is printed and that coefficient is left unchanged.
 *
 * @return Number of coefficients strengthened
 *
 * TODO If k is nonbasic at a nonzero bound, what do we do?
 */
int strengthenCut(
    /// [out] strengthened cut coefficients
    std::vector<double>& str_coeff,
    /// [out] strengthened cut rhs
    double& str_rhs,
    /// [in] number of nonzero cut coefficients
    const int num_elem,
    /// [in] indices of nonzero cut coefficients
    const int* const ind,
    /// [in] nonzero cut coefficients
    const double* const coeff,
    /// [in] original cut rhs
    const double rhs,
    /// [in] disjunction
    const Disjunction* const disj,
    /// [in] Farkas multipliers for each of the terms of the disjunction (each is a vector of length m + num_disj_ineqs + n)
    const CutCertificate& v,
    /// [in] original solver (used to get globally-valid lower bounds for the disjunctive terms)
    const OsiSolverInterface* const solver,
    /// [in] logfile for error printing
    FILE* logfile,
    /// [in] IP solution to original problem (will usually be empty unless you are debugging)
    const std::vector<double>& ip_solution) {
  // Set up original cut coeff and rhs
  str_rhs = rhs;
  str_coeff.clear();
  str_coeff.resize(solver->getNumCols(), 0.0);
  for (int i = 0; i < num_elem; i++) {
    str_coeff[ind[i]] = coeff[i];
  }

  if (!disj) { return 0; }
  const int num_rows = solver->getNumRows();
  const int num_cols = solver->getNumCols();

  if (!disj->common_ineqs.empty()) {
    warning_msg(warnstring, "strengthenCut: disjunctions with common inequalities are not supported; cut not strengthened.\n");
    return 0;
  }

  // Terms used for strengthening: those with a certificate
  std::vector<int> terms;
  for (int term_ind = 0; term_ind < (int) disj->terms.size(); term_ind++) {
    const DisjunctiveTerm& term = disj->terms[term_ind];
    if (!term.is_feasible) {
      continue;
    }
    if (term_ind >= (int) v.size() || v[term_ind].empty()) {
      warning_msg(warnstring, "strengthenCut: term %d is feasible but has no certificate; cut not strengthened.\n", term_ind);
      return 0;
    }
    if (!term.ineqs.empty()) {
      warning_msg(warnstring, "strengthenCut: terms with inequalities are not supported; cut not strengthened.\n");
      return 0;
    }
    if ((int) v[term_ind].size() != getBoundMultiplierIndex(disj, term_ind, num_rows, num_cols)) {
      warning_msg(warnstring, "strengthenCut: certificate of term %d has %d entries, expected %d; cut not strengthened.\n",
          term_ind, (int) v[term_ind].size(), getBoundMultiplierIndex(disj, term_ind, num_rows, num_cols));
      return 0;
    }
    terms.push_back(term_ind);
  }
  if (terms.size() < 2) { return 0; }

  // Get globally-valid lower bound for each of the disjunctive terms
  // and use this to set up term-by-term coefficients for strengthening
  std::vector<double> lb_term(disj->terms.size(), 0.0); // u^t_0 (D^t_0 - ell^t)
  for (const int term_ind : terms) {
    const DisjunctiveTerm& term = disj->terms[term_ind];
    const int num_common = (int) disj->common_changed_var.size();
    const int num_disj_ineqs = num_common + (int) term.changed_var.size();

    for (int bound_ind = 0; bound_ind < num_disj_ineqs; bound_ind++) {
      const bool is_common = (bound_ind < num_common);
      const int real_bound_ind = is_common ? bound_ind : bound_ind - num_common;
      const int var = is_common ? disj->common_changed_var[real_bound_ind] : term.changed_var[real_bound_ind];
      const int bound = is_common ? disj->common_changed_bound[real_bound_ind] : term.changed_bound[real_bound_ind];
      const double val = is_common ? disj->common_changed_value[real_bound_ind] : term.changed_value[real_bound_ind];
      const double mult = (bound <= 0) ? 1.0 : -1.0;
      const double bd = (bound <= 0) ? solver->getColLower()[var] : solver->getColUpper()[var];
      double lb = mult * bd;
      if (isInfinity(std::abs(lb))) {
        // No bound readily available; try to optimize to find one
        // (read from the solution rather than the objective value, which would include any objective offset)
        OsiSolverInterface* tmpSolver = solver->clone();
        addToObjectiveFromPackedVector(tmpSolver, NULL, true);
        setConstantObjectiveFromPackedVector(tmpSolver, mult, 1, &var);
        tmpSolver->setObjSense(1.0);
        tmpSolver->resolve();
        checkSolverOptimality(tmpSolver, false);
        if (tmpSolver->isProvenOptimal()) {
          lb = mult * tmpSolver->getColSolution()[var];
        }
        delete tmpSolver;
        if (isInfinity(std::abs(lb))) {
          warning_msg(warnstring,
              "Cannot strengthen cut using this disjunction because variable %d is missing its %s bound.\n",
              var, mult > 0 ? "lower" : "upper");
          return 0;
        }
      } // check if lb is infinite

      const double diff = mult * val - lb; // D^t_0 - ell^t for this row
      const double u = v[term_ind][num_rows + bound_ind];
      if (!isZero(u) && !isZero(diff)) {
        lb_term[term_ind] += u * diff;
        if (isZero(lb_term[term_ind])) {
          lb_term[term_ind] = 0.;
        }
      }
    } // loop over bounds

    // The monoid argument needs d_t = u^t_0 (D^t_0 - ell^t) >= 0
    if (lb_term[term_ind] < 0.) {
      if (lb_term[term_ind] >= -1e-7) {
        lb_term[term_ind] = 0.;
      } else {
        warning_msg(warnstring,
            "strengthenCut: term %d has u^t_0 (D^t_0 - ell^t) = %g < 0; cut not strengthened.\n",
            term_ind, lb_term[term_ind]);
        return 0;
      }
    }
  } // loop over terms

  // Setup monoidal cut strengthening IP (needed for more than two terms)
  OsiSolverInterface* mono = NULL;

  // Now try to strengthen the coefficients on the integer-restricted variables
  int num_coeffs_changed = 0;
  for (int col = 0; col < num_cols; col++) {
    if (!solver->isInteger(col)) continue;

    // Check if both lower and upper bound have positive multipliers across all terms
    int lt_zero_ind = -1, gt_zero_ind = -1;
    for (const int term_ind : terms) {
      const double ukt = v[term_ind][getBoundMultiplierIndex(disj, term_ind, num_rows, col)];
      if (lessThanVal(ukt, 0)) {
        if (lt_zero_ind == -1) lt_zero_ind = term_ind;
      } else if (greaterThanVal(ukt, 0)) {
        if (gt_zero_ind == -1) gt_zero_ind = term_ind;
      }
      if (lt_zero_ind != -1 && gt_zero_ind != -1) break;
    } // loop over terms
    const double mult = (gt_zero_ind == -1) ? -1 : 1.;

#ifdef USE_CBC
    if (!mono && terms.size() > 2) {
      mono = new SolverInterface;
      setupMonoidalIP(mono, col, disj, terms, lb_term, v, solver, mult);
    } else if (mono != NULL) {
      updateMonoidalIP(mono, col, disj, terms, v, solver, mult);
    }
#endif

    double new_coeff = str_coeff[col];
    double new_rhs = str_rhs;
    if (strengthenCutCoefficient(new_coeff, new_rhs, col, str_coeff[col], disj, terms, lb_term, v, solver, mono, logfile)) {
      if (!ip_solution.empty()) {
        const double activity = dotProduct(str_coeff.data(), ip_solution.data(), num_cols)
            + (new_coeff - str_coeff[col]) * ip_solution[col];
        if (lessThanVal(activity, new_rhs, 1e-3)) {
          error_msg(errorstring,
              "strengthenCut: Cut would remove the given IP solution after strengthening col %d (activity: %.10f, rhs: %.10f); coefficient left unchanged.\n",
              col, activity, new_rhs);
          writeErrorToLog(errorstring, logfile);
          continue;
        }
        if (lessThanVal(activity, new_rhs)) {
          warning_msg(warnstring, "Cut removes optimal solution after strengthening col %d. Activity: %.10f. Rhs: %.10f.\n", col, activity, new_rhs);
        }
      }
      str_coeff[col] = new_coeff;
      str_rhs = new_rhs;
      num_coeffs_changed += 1;
    } // if coefficient strengthened, updated num_coeffs_changed and check continued correctness
  } // loop over cols

  if (mono) { delete mono; }

  return num_coeffs_changed;
} /* strengthenCut */

/// Calculate new cut coefficient (we need to minimize over monoids m)
/// \return Whether the coefficient has changed
bool strengthenCutCoefficient(
    /// [out] strengthened cut coeff
    double& str_coeff,
    /// [out] strengthened cut rhs
    double& str_rhs,
    /// [in] variable for which the coefficient is being changed
    const int var,
    /// [in] original coeff
    const double coeff,
    /// [in] disjunction
    const Disjunction* const disj,
    /// [in] indices of the terms used (each has a certificate)
    const std::vector<int>& terms,
    /// [in] u^t_0 (D^t_0 - ell^t) for all t (indexed by term index)
    const std::vector<double>& lb_term,
    /// [in] Farkas multipliers for each of the terms of the disjunction (each is a vector of length num_rows + num_disj_term_ineqs + num_cols)
    const CutCertificate& v,
    /// [in] original solver
    const OsiSolverInterface* const solver,
    /// [in/out] monoidal cut strengthening solver (req'd for more than 2 terms),
    OsiSolverInterface* const mono,
    /// [in] logfile for error printing
    FILE* logfile) {
  const int num_terms = terms.size();
  const int num_rows = solver->getNumRows();
  if (num_terms < 2 || (num_terms > 2 && !mono)) {
    str_coeff = coeff;
    return false;
  }

  // Check if complementing is necessary (translating may be necessary too)
  // Complementing happens if the multiplier is on the bound on var is negative, which means x_k <= bound is in effect
  // Theory assumes that x_k >= 0 is the bound, so generically strengthening a cut
  //   alpha x >= beta
  // (in which x_k <= g_k is being used)
  // is equivalent to substituting y_k = g_k - x_k and strengthening
  //   alpha_{-k} x_{-k} + alpha_k (g_k - y_k) >= beta
  // or (moving constant terms to the right-hand side)
  //  alpha_{-k} x_{-k} - alpha_k y_k >= beta - alpha_k g_k.
  // Once we have a strengthened coefficient for x_k, say gamma, we need to uncomplement to get back to the x-space:
  //  alpha_{-k} x_{-k} - gamma_k (g_k - x_k) >= beta - alpha_k g_k
  //  ==>  alpha_{-k} x_{-k} + gamma_k x_k >= beta + (gamma_k - alpha_k) g_k.
  //
  // An analogous situation happens when we have x_k >= ell_k (not equal to 0)
  // In this case, the cut the right-hand side of the strengthened cut becomes
  //   beta + (gamma_k - alpha_k) ell_k.
  int lt_zero_ind = -1, gt_zero_ind = -1;
  for (const int term_ind : terms) {
    const double ukt = v[term_ind][getBoundMultiplierIndex(disj, term_ind, num_rows, var)];
    if (lessThanVal(ukt, 0)) {
      if (lt_zero_ind == -1) lt_zero_ind = term_ind;
    } else if (greaterThanVal(ukt, 0)) {
      if (gt_zero_ind == -1) gt_zero_ind = term_ind;
    }
    if (lt_zero_ind != -1 && gt_zero_ind != -1) break;
  } // loop over terms
  // If some terms use the lower bound on var and others the upper bound (multipliers of both signs),
  // the lower bound is used (mult = 1) and the terms using the upper bound get zero slack (see #monoidRowLB),
  // so they allow no decrease of the coefficient; this is valid.
  const double mult = (gt_zero_ind == -1) ? -1 : 1.;
  str_coeff = mult * coeff;

  if (num_terms == 2 && !mono) {
    const std::vector<std::vector<int> > m_options = { {0, 0}, {1, -1}, {-1, 1}, {-2, 2}, {2, -2} };
    double min_max_term_val = std::numeric_limits<double>::max();
    for (const auto& m : m_options) {
      double max_term_val = std::numeric_limits<double>::lowest();
      for (int pos = 0; pos < num_terms; pos++) {
        const int term_ind = terms[pos];
        const double utk = v[term_ind][getBoundMultiplierIndex(disj, term_ind, num_rows, var)];
        const double curr_val = monoidRowLB(utk, mult) + lb_term[term_ind] * m[pos];
        if (curr_val > max_term_val) {
          max_term_val = curr_val;
        }
      }
      if (max_term_val < min_max_term_val) {
        min_max_term_val = max_term_val;
      }
    } // loop over monoid options

    if (!isZero(min_max_term_val) && !isInfinity(min_max_term_val)) {
      str_coeff += min_max_term_val;
    }
  } // if mono solver not given
  else {
#ifdef USE_CBC
    CbcModel model(*mono); // clones mono
    setIPSolverParameters(&model, mono->messageHandler()->logLevel());
    model.setMaximumSeconds(5);
    model.branchAndBound();
    if (model.status() != 0 || !model.isProvenOptimal() || !model.bestSolution()) {
      // Might time out
      warning_msg(warnstring, "Failed to optimize monoidal strengthening solver for var %d. Model status: %d.\n", var, model.status());
    } else {
      // Round the m_t to integers and recompute gamma = max_t (rowLB_t + d_t m_t) from them,
      // since Cbc's integrality tolerance times d_t could otherwise over-strengthen
      const double* sol = model.bestSolution();
      std::vector<double> m(num_terms);
      double sum_m = 0.;
      for (int pos = 0; pos < num_terms; pos++) {
        m[pos] = std::round(sol[pos]);
        sum_m += m[pos];
      }
      if (sum_m >= 0.) {
        double gamma = std::numeric_limits<double>::lowest();
        for (int pos = 0; pos < num_terms; pos++) {
          gamma = std::max(gamma, mono->getRowLower()[pos] + lb_term[terms[pos]] * m[pos]);
        }
        if (!isZero(gamma) && !isInfinity(std::abs(gamma))) {
          str_coeff += gamma;
        }
      }
    }
#endif
  } // more than two terms

  str_coeff *= mult; // 2024-06-06 fixed bug: previously was done after checking isVal, overcounting # str coeffs
  if (!isVal(str_coeff, coeff)) {
    // If complemented, adjust right-hand side
    // (with the bound rounded to an integer: the monoid argument needs x_k - bound to be integer)
    if (mult < 0) {
      const double ub = integerBound(solver, var, true);
      if (isInfinity(ub)) {
        str_coeff = coeff;
        return false;
      }
      if (!isZero(ub)) {
        str_rhs += (str_coeff - coeff) * ub;
      }
    }

    // Translate if the lower bound on var is nonzero
    if (mult > 0) {
      const double lb = integerBound(solver, var, false);
      if (isInfinity(-lb)) {
        str_coeff = coeff;
        return false;
      }
      if (!isZero(lb)) {
        str_rhs += (str_coeff - coeff) * lb;
      }
    }
    return true;
  } // check if strengthening happened
  else {
    str_coeff = coeff;
    return false;
  }
} /* strengthenCutCoefficient */

/**
 * @brief Creates monoidal strengthening IP
 *
 * @details Let d_t := u^t_0 (D^t_0 - \ell^t), for the terms t in \p terms
 *
 * min_{\gamma_k, m \in \Z^T} \gamma_k + \alpha_k (we leave out \alpha_k in the formulation as it is a constant)
 *    - d_t m_t + gamma \ge -u^t_k    for all t
 *   \sum_t m_t         \ge 0
 *          m_t         \in \Z        for all t (we should add bounds to make it easier)
 */
void setupMonoidalIP(
    /// [in/out] monoidal IP solver (memory needs to already have been allocated)
    OsiSolverInterface* const mono,
    /// [in] variable for which the coefficient is being changed
    const int var,
    /// [in] disjunction
    const Disjunction* const disj,
    /// [in] indices of the terms used (each has a certificate)
    const std::vector<int>& terms,
    /// [in] u^t_0 (D^t_0 - \ell^t) for all t (indexed by term index)
    const std::vector<double>& lb_term,
    /// [in] Farkas multipliers for each of the terms of the disjunction
    const CutCertificate& v,
    /// [in] original solver
    const OsiSolverInterface* const solver,
    /// [in] multiplier on utk (negative 1 if the upper bound is being used for all terms, so we will later complement)
    const double mult) {
  if (!disj || !mono) return;
  const int num_terms = terms.size();
  const int num_cols = num_terms + 1; // m_t for all t; gamma
  const int num_rows = num_terms + 1; // \sum_t m_t \ge 0; gamma - d_t m_t \ge -u^t_k

  CoinPackedMatrix mx; // create a new col-ordered matrix
  mx.reverseOrdering(); // make it row-ordered
  mx.setDimensions(0, num_cols);
  mx.reserve(num_rows, 3 * num_terms, false);

  std::vector<double> rowLB(num_rows, 0.);

  // -d_t m_t + gamma \ge -u^t_k
  for (int pos = 0; pos < num_terms; pos++) {
    const int term_ind = terms[pos];
    const int column[2] = { pos, num_terms };
    const double element[2] = { -1. * lb_term[term_ind], 1. };
    mx.appendRow(2, column, element);

    const double utk = v[term_ind][getBoundMultiplierIndex(disj, term_ind, solver->getNumRows(), var)];
    rowLB[pos] = monoidRowLB(utk, mult);
  } // loop over terms

  // \sum_t m_t \ge 0
  std::vector<int> column(num_terms);
  std::vector<double> element(num_terms, 1.);
  for (int pos = 0; pos < num_terms; pos++) {
    column[pos] = pos;
  }
  mx.appendRow(num_terms, column.data(), element.data());
  rowLB[num_terms] = 0;

  // Column bounds
  std::vector<double> colLB(num_cols, -1 * solver->getInfinity());
  std::vector<double> colUB(num_cols, solver->getInfinity());

  // Objective
  std::vector<double> obj(num_cols, 0.);
  obj[num_cols - 1] = 1.;

  // Load problem
  // Defaults (in COIN-OR):
  // colLB: 0 **** We want it to be -inf
  // colUB: inf
  // obj coeff: 0 **** We set it to be minimize gamma
  // rowSense: >=
  // rhs: 0 **** We want this to be as above
  // rowRange: 0
  mono->loadProblem(mx, colLB.data(), colUB.data(), obj.data(), rowLB.data(), NULL);
  mono->disableFactorization();

  for (int pos = 0; pos < num_terms; pos++) {
    mono->setInteger(pos);
  }

  // Set message handling
  setLPSolverParameters(mono, solver->messageHandler()->logLevel());
} /* setupMonoidalIP */

void updateMonoidalIP(
    /// [in/out] monoidal solver (assumed to already be set up)
    OsiSolverInterface* const mono,
    /// [in] variable for which we are changing the coefficients
    const int var,
    /// [in] disjunction
    const Disjunction* const disj,
    /// [in] indices of the terms used (each has a certificate)
    const std::vector<int>& terms,
    /// [in] Farkas multipliers for each of the terms of the disjunction
    const CutCertificate& v,
    /// [in] original solver
    const OsiSolverInterface* const solver,
    /// [in] multiplier on utk (negative 1 if the upper bound is being used for all terms, so we will later complement)
    const double mult) {
  if (!disj || !mono) { return; }
  for (int pos = 0; pos < (int) terms.size(); pos++) {
    const int term_ind = terms[pos];
    const double utk = v[term_ind][getBoundMultiplierIndex(disj, term_ind, solver->getNumRows(), var)];
    mono->setRowLower(pos, monoidRowLB(utk, mult));
  } // loop over terms
} /* updateMonoidalIP */

/// @details As applyStrengtheningCertificateHelper in akazachk/strengthening:
/// each cut is strengthened with #strengthenCut using its certificate \p v[cut],
/// and replaced (left-hand side and right-hand side) if any coefficient changed.
/// Nothing is strengthened if the disjunction recorded an integer-feasible solution found while it was built, as in akazachk/strengthening.
/// This skip is conservative, not required: the strengthened cut is valid over the union of the terms,
/// the same set on which the original cut is valid (a solution outside every term may be removed by either).
/// @return Number of cuts changed
int strengthenCuts(
    /// [in/out] cuts (alpha x >= beta), strengthened in place
    OsiCuts& cuts,
    /// [in] certificates, [cut][term][multiplier], e.g., from #getCertificatesForCuts
    const std::vector<CutCertificate>& v,
    /// [in] disjunction from which the cuts were generated
    const Disjunction* const disj,
    /// [in] solver on which the cuts were generated
    const OsiSolverInterface* const solver,
    /// [in] logfile for error printing
    FILE* logfile,
    /// [out] (optional) number of coefficients strengthened per cut
    std::vector<int>* const num_coeffs_str) {
  const int num_cuts = cuts.sizeRowCuts();
  if (num_coeffs_str) { num_coeffs_str->assign(num_cuts, 0); }
  if (!disj || disj->terms.empty() || !disj->integer_sol.empty()) {
    return 0;
  }

  int num_cuts_changed = 0;
  for (int cut_ind = 0; cut_ind < num_cuts && cut_ind < (int) v.size(); cut_ind++) {
    OsiRowCut* cut = cuts.rowCutPtr(cut_ind);
    if (!isInfinity(cut->ub(), solver->getInfinity())) {
      continue; // only cuts alpha x >= beta (with no upper bound) are handled
    }
    const CoinPackedVector lhs = cut->row();
    std::vector<double> str_coeff;
    double str_rhs;
    const int curr_num_coeffs_str = strengthenCut(str_coeff, str_rhs,
        lhs.getNumElements(), lhs.getIndices(), lhs.getElements(), cut->lb(),
        disj, v[cut_ind], solver, logfile);
    if (num_coeffs_str) { (*num_coeffs_str)[cut_ind] = curr_num_coeffs_str; }

    // Replace row if any coefficients were strengthened
    if (curr_num_coeffs_str > 0) {
      CoinPackedVector strCutCoeff;
      for (int col = 0; col < (int) str_coeff.size(); col++) {
        if (str_coeff[col] != 0.) {
          strCutCoeff.insert(col, str_coeff[col]);
        }
      }
      cut->setRow(strCutCoeff);
      cut->setLb(str_rhs);
      num_cuts_changed++;
    }
  } // loop over cuts
  return num_cuts_changed;
} /* strengthenCuts */
