/**
 * @file strengthen.hpp
 * @author A. M. Kazachkov
 * @date 2019-11-18
 * @brief Farkas certificates of disjunctive cuts and monoidal strengthening of the cuts from those certificates
 *
 * Library code only: nothing in the default vpc run calls it.
 * Typical use, for cuts generated from disjunction \p disj on \p solver:
 * \code
 * std::vector<CutCertificate> v; // [cut][term][multiplier]
 * std::vector<std::vector<CertificateStatus> > status; // [cut][term]
 * getCertificatesForCuts(v, status, cuts, disj, solver);
 * strengthenCuts(cuts, v, disj, solver); // replaces each cut whose coefficients can be strengthened
 * \endcode
 *
 * Certificates are computed from the term's LP minimizing the cut's left-hand side:
 * by default from the dual solution (row prices and reduced costs) of that LP;
 * with the build flag USE_EIGEN, by solving a linear system on the optimal basis with Eigen, as in akazachk/strengthening.
 * Certificates of infeasible terms (dual rays) are not computed.
 * Cuts are of the form alpha x >= beta (OsiRowCut with lb = beta and no upper bound), as CglVPC generates them.
 *
 * Ported from akazachk/strengthening@2a93eb6 (include/strengthen.hpp, src/cut/strengthen.cpp).
 */
#pragma once

#include <cstdio> // FILE
#include <limits>
#include <string>
#include <vector>

// COIN-OR files
class OsiSolverInterface;
class OsiCuts;

// Project files
#include "CutCertificate.hpp" // TermCutCertificate and CutCertificate
class Disjunction;

/// @brief Outcome of computing a certificate for one (cut, term) pair
enum class CertificateStatus {
  SUCCESS = 0,          ///< certificate computed and checked: it gives the cut's coefficients
  TERM_INFEASIBLE,      ///< the term is infeasible (flagged so in the disjunction, or its LP is proven infeasible); no certificate
  TERM_NOT_SOLVED,      ///< an LP for the term stopped without proof of optimality or infeasibility
  CUT_NOT_VALID,        ///< the cut is not valid for the term: its left-hand side is unbounded below, or the certificate implies a lower right-hand side
  CERTIFICATE_MISMATCH, ///< the computed multipliers do not give the cut's coefficients
  NUM_CERTIFICATE_STATUSES
}; /* CertificateStatus */

/// @brief Name of \p status (for printing)
std::string certificateStatusName(const CertificateStatus status);

/// @brief Number of disjunctive rows (rows 2-5 in CutCertificate.hpp) of term \p term_ind of \p disj
int getNumDisjunctiveRows(const Disjunction* const disj, const int term_ind);

/// @brief Index in a term certificate of the multiplier on the bound of column \p col (row 6 in CutCertificate.hpp)
int getBoundMultiplierIndex(const Disjunction* const disj, const int term_ind, const int num_rows, const int col);

/// @brief Build the LP of term \p term_ind of \p disj on \p solver, with every disjunctive row added explicitly (as described in CutCertificate.hpp), and solve it
CertificateStatus getTermSolverForCertificate(
    OsiSolverInterface*& termSolver,
    const Disjunction* const disj,
    const int term_ind,
    const OsiSolverInterface* const solver,
    const double DIFFEPS = 1e-3,
    FILE* logfile = NULL);

/// @brief Farkas certificate for a single term, given a valid cut (in sparse form) and the term's LP
CertificateStatus getCertificate(
    TermCutCertificate& v,
    const int num_elem,
    const int* const ind,
    const double* const coeff,
    OsiSolverInterface* const term_solver,
    FILE* logfile = NULL,
    const double rhs = std::numeric_limits<double>::lowest());

/// @brief Farkas certificate of a cut for term \p term_ind of \p disj, including the changes common to all terms
CertificateStatus getCertificateForTerm(
    TermCutCertificate& v,
    const int num_elem,
    const int* const ind,
    const double* const coeff,
    const OsiSolverInterface* const solver,
    const Disjunction* const disj,
    const int term_ind,
    const double DIFFEPS = 1e-3,
    FILE* logfile = NULL,
    const double rhs = std::numeric_limits<double>::lowest());

/// @brief Certificates of every cut in \p cuts for every term of \p disj (one term LP per term)
int getCertificatesForCuts(
    std::vector<CutCertificate>& v,
    std::vector<std::vector<CertificateStatus> >& status,
    const OsiCuts& cuts,
    const Disjunction* const disj,
    const OsiSolverInterface* const solver,
    const double DIFFEPS = 1e-3,
    FILE* logfile = NULL);

/// @brief Monoidal strengthening of the coefficients on integer variables of a cut, given its certificate
int strengthenCut(
    std::vector<double>& str_coeff,
    double& str_rhs,
    const int num_elem,
    const int* const ind,
    const double* const coeff,
    const double rhs,
    const Disjunction* const disj,
    const CutCertificate& v,
    const OsiSolverInterface* const solver,
    FILE* logfile = NULL,
    const std::vector<double>& ip_solution = {});

/// @brief Calculate new cut coefficient on variable \p var (minimizing over the monoid)
bool strengthenCutCoefficient(
    double& str_coeff,
    double& str_rhs,
    const int var,
    const double coeff,
    const Disjunction* const disj,
    const std::vector<int>& terms,
    const std::vector<double>& lb_term,
    const CutCertificate& v,
    const OsiSolverInterface* const solver,
    OsiSolverInterface* const mono,
    FILE* logfile = NULL);

/// @brief Creates monoidal strengthening IP
void setupMonoidalIP(
    OsiSolverInterface* const mono,
    const int var,
    const Disjunction* const disj,
    const std::vector<int>& terms,
    const std::vector<double>& lb_term,
    const CutCertificate& v,
    const OsiSolverInterface* const solver,
    const double mult);

/// @brief Change relevant rhs for rows of monoidal IP set up as in setupMonoidalIP
void updateMonoidalIP(
    OsiSolverInterface* const mono,
    const int var,
    const Disjunction* const disj,
    const std::vector<int>& terms,
    const CutCertificate& v,
    const OsiSolverInterface* const solver,
    const double mult);

/// @brief Strengthen every cut in \p cuts with #strengthenCut, replacing the cuts in place; returns the number of cuts changed
int strengthenCuts(
    OsiCuts& cuts,
    const std::vector<CutCertificate>& v,
    const Disjunction* const disj,
    const OsiSolverInterface* const solver,
    FILE* logfile = NULL,
    std::vector<int>* const num_coeffs_str = NULL);
