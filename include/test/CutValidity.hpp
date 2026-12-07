/**
 * @file CutValidity.hpp
 * @brief Check that cuts are valid for every term of a disjunction (LP-based), and that they keep a known solution
 *
 * For each term of the disjunction, the term LP is built the way the cut generator builds it
 * (see Disjunction::getSolverForTerm and CglVPC::setupConstraints): the original LP,
 * plus the bounds changed at the root (common to all terms), plus the bounds changed at the term,
 * plus the term's extra inequalities.
 * For each cut lb <= a x <= ub and each term, minimize a x over the term LP (if lb is finite)
 * and maximize a x (if ub is finite); the result must satisfy the cut up to a tolerance.
 *
 * Terms whose LP is proven infeasible are skipped. A term LP that stops without a proof
 * (optimal, primal infeasible, or unbounded), e.g., on an iteration or time limit, on an objective limit,
 * or because of numerical trouble (including a Clp solution that is optimal only before unscaling and
 * cannot be cleaned), is an error, never a pass. Objective limits on the given solver are removed for the term LPs.
 * A check in which no term is feasible (no terms, or every term infeasible) is vacuous, and is an error
 * unless CutValidityOptions::allow_vacuous is set.
 *
 * What this check does not cover:
 * - Cuts that are valid only for the integer points of the terms, e.g., cuts strengthened later
 *   (the certificate / monoidal strengthening of P10): such cuts can be correct and still fail here,
 *   since this check is against each term's LP relaxation.
 * - Leaves of the branch-and-bound tree that are not in Disjunction::terms, such as nodes pruned by bound
 *   (or by integrality, whose solution is kept in Disjunction::integer_sol, which is checked as a point):
 *   cuts may remove parts of them, and this check does not look at them.
 *
 * Used by the unit tests (src/test/TestCutValidity.cpp); it is not part of the vpc binary.
 */
#pragma once

#include <limits>
#include <string>
#include <vector>

class OsiSolverInterface;
class OsiCuts;
class OsiRowCut;
class Disjunction;

/// @brief Options for #checkCutsOnDisjunction and #checkCutsOnSolution
struct CutValidityOptions {
  /**
   * @brief A cut lb <= a x passes on a term when min { a x : x in term } >= lb - tol,
   *        with tol = rel_tol * max(1, |lb|, ||a||_inf) (and similarly for ub)
   * @details The cut generator works with tolerances around 1e-7 (LP feasibility, RAYEPS),
   *          and VPCs are scaled so that |rhs| is often 1 but can be much larger.
   *          The LP solution of a term may violate its bounds and rows by about the LP's feasibility tolerance,
   *          which moves a x by about that tolerance times the size of the coefficients,
   *          so the tolerance is relative to the larger of |rhs| and the largest |coefficient|, with an absolute floor of rel_tol.
   */
  double rel_tol = 1e-6;
  /// @brief Time limit in seconds for each LP solve (Clp only; <= 0 means no limit); an LP stopped on it is an error
  double lp_time_limit = 60.;
  /// @brief Also check the cuts against the integer-feasible solution stored in the disjunction (Disjunction::integer_sol), if any
  bool check_disj_integer_sol = true;
  /// @brief Accept a vacuous check (no term of the disjunction is feasible) instead of reporting it as an error
  bool allow_vacuous = false;
}; /* CutValidityOptions */

/// @brief Status of an LP as the check classifies it (see #getCutValidityLPStatus)
enum class CutValidityLPStatus {
  OPTIMAL = 0, ///< proven optimal (for Clp: secondary status 0 and no infeasibilities left)
  INFEASIBLE,  ///< proven primal infeasible (for Clp: status 1 with secondary status other than 1, a stop on the dual objective limit)
  UNBOUNDED,   ///< proven dual infeasible
  UNSOLVED     ///< anything else: abandoned, iteration or time limit, objective limit, unclean optimum
}; /* CutValidityLPStatus */

/// @brief Where a cut was found to be violated
enum class CutViolationSource {
  TERM = 0,        ///< a disjunctive term (#CutViolation::term_index is its index in Disjunction::terms)
  DISJ_INTEGER_SOL, ///< the integer-feasible solution stored in the disjunction (Disjunction::integer_sol)
  KNOWN_SOLUTION   ///< a given (integer-feasible) solution of the original problem
}; /* CutViolationSource */

/// @brief One violated cut
struct CutViolation {
  int cut_index = -1;   ///< index of the cut in the OsiCuts that was checked
  int term_index = -1;  ///< index of the term in Disjunction::terms (only for #CutViolationSource::TERM)
  CutViolationSource source = CutViolationSource::TERM; ///< where the violation was found
  bool upper = false;   ///< false: the side lb <= a x is violated (value < rhs); true: the side a x <= ub is violated (value > rhs)
  double value = 0.;    ///< min (or max, if #upper) of a x over the term (-inf / +inf if unbounded), or a x at the solution
  double rhs = 0.;      ///< lb (or ub, if #upper) of the cut
  double tol = 0.;      ///< tolerance that was used

  /// @brief One-line description, e.g., "cut 3 term 5: min 0.99 < rhs 1 (tol 1e-06)"
  std::string toString() const;
}; /* CutViolation */

/// @brief Result of #checkCutsOnDisjunction
struct CutValidityResult {
  int num_cuts = 0;             ///< number of cuts checked
  int num_terms = 0;            ///< number of terms in the disjunction
  int num_terms_checked = 0;    ///< number of terms whose LP is feasible (every cut was checked on these)
  int num_terms_infeasible = 0; ///< number of terms whose LP is proven infeasible (skipped)
  std::vector<CutViolation> violations; ///< every violated (cut, term) pair
  std::vector<std::string> errors;      ///< LPs that stopped without a proof, or a malformed input; any error means the check did not pass
  /// @brief Largest value of (rhs - min a x) / max(1, |rhs|, ||a||_inf) over checked (cut, term) pairs (and the analogue for upper sides);
  ///        negative when every cut is strictly satisfied on every term; useful to judge the tolerance
  double max_scaled_violation = -std::numeric_limits<double>::infinity();
  /// @brief True when no term was found feasible (no terms, or every term infeasible or unsolved), so no cut was checked on a term;
  ///        then #errors has an entry unless CutValidityOptions::allow_vacuous is set
  bool vacuous = false;
  /// @brief min_activity[cut][term] = min { a x : x in term } for cuts with a finite lb
  ///        (-1e30 if unbounded; NaN if the term was not checked or the cut has no finite lb)
  std::vector<std::vector<double> > min_activity;

  /// @brief True when there are no violations and no errors
  inline bool passed() const { return violations.empty() && errors.empty(); }

  /// @brief Multi-line summary followed by one line per violation and per error
  std::string toString() const;
}; /* CutValidityResult */

/**
 * @brief Check that every cut in \p cuts is valid for every term of \p disj
 * @param solver The LP relaxation the disjunction was built from
 *        (the solver passed to CglVPC::generateCuts; the cuts and the disjunction refer to its columns).
 *        It is not changed: each term is solved on a clone, with objective sense minimize.
 * @param disj The disjunction (terms after a partial branch-and-bound tree, with the bounds changed at the root).
 *        Every term is solved, including those marked infeasible (DisjunctiveTerm::is_feasible == false);
 *        only terms whose LP is proven infeasible are skipped.
 * @param cuts Cuts to check (e.g., generated by CglVPC, or read with readCutsFromFile)
 */
CutValidityResult checkCutsOnDisjunction(
    const OsiSolverInterface* const solver,
    const Disjunction* const disj,
    const OsiCuts& cuts,
    const CutValidityOptions& options = CutValidityOptions());

/**
 * @brief Check that no cut in \p cuts removes the solution \p sol of the original problem
 * @details Each cut lb <= a x <= ub must satisfy a sol >= lb - tol and a sol <= ub + tol, with tol as in #CutValidityOptions::rel_tol.
 *          Returns one #CutViolation (source #CutViolationSource::KNOWN_SOLUTION) per violated cut;
 *          if \p sol is shorter than a cut's largest index, \p errors gets a message and the cut is skipped.
 */
std::vector<CutViolation> checkCutsOnSolution(
    const OsiCuts& cuts,
    const std::vector<double>& sol,
    std::vector<std::string>& errors,
    const CutValidityOptions& options = CutValidityOptions());

/// @brief The tolerance used for a cut side with right-hand side \p rhs and largest |coefficient| \p max_abs_coeff:
///        rel_tol * max(1, |rhs|, max_abs_coeff)
double cutValidityTolerance(const double rhs, const double max_abs_coeff, const CutValidityOptions& options);

/// @brief Largest absolute value of a coefficient of \p cut (0 for an empty cut)
double cutMaxAbsCoeff(const OsiRowCut& cut);

/// @brief Classify the status of \p si after a solve (reads Clp's status and secondary status directly when \p si is an OsiClpSolverInterface)
CutValidityLPStatus getCutValidityLPStatus(const OsiSolverInterface* const si);
