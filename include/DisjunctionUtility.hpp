/**
 * @file DisjunctionUtility.hpp
 * @brief Helper functions used when a disjunction (or its cuts) is reused on a related instance,
 * such as comparing the data of two solvers and reading the objective value from a solution file,
 * and creating temporary files in a chosen folder.
 *
 * It also has the helpers that build a disjunction as all leaves of a full binary tree
 * (VPCEventHandler::saveInformationWithPrunes, with --save_full_tree) and check that it is one (#isFullBinaryTree).
 *
 * These are kept out of include/common/utility.hpp so that the common files stay unchanged.
 * Names and signatures follow those in spkelle2/vpc, so that code written against that fork keeps compiling
 * (with this header included in addition to utility.hpp).
 */
#pragma once

#include <cstddef> // size_t
#include <string>
#include <vector>

class OsiSolverInterface;
class DisjunctiveTerm;

/// @brief Check if two solvers have the same coefficient matrix,
/// considering only rows with nonzero multipliers if \p multipliers is provided
bool sameCoefficientMatrix(const OsiSolverInterface* solver1, const OsiSolverInterface* solver2,
                           const std::vector<double>* multipliers = nullptr);

/// @brief Check if two solvers have the same objective coefficients
bool sameObjective(const OsiSolverInterface* solver1, const OsiSolverInterface* solver2);

/// @brief Check if two solvers have the same constraint and variable bounds
bool sameBounds(const OsiSolverInterface* solver1, const OsiSolverInterface* solver2);

/// @brief Retrieve solution from a file \p filename, and the objective value into \p obj_val (if not nullptr)
/// from the (last) line "# Objective value = <value>"
/// @return Whether an objective value was read; callers should test this rather than check \p obj_val for NaN
/// (NaN checks are unreliable with -ffast-math, which the Makefile uses)
bool getSolFromFile(const char* filename, std::vector<double>& sol, double* obj_val);

/// @brief Create temporary filename in folder \p tmp_folder (or in /tmp if \p tmp_folder is empty)
void createTmpFilename(std::string& f_name, const std::string add_ext, const std::string tmp_folder);

/// @name Building a disjunction as the leaves of a full binary tree (spkelle2/vpc names and signatures)
///@{
/**
 * @brief Indices of the bound changes leading to a child (\p child_var, \p child_bound, \p child_value)
 * that are not among the parent's (e.g., bounds tightened by strong branching at the child)
 * @details A bound change is a triple (variable, bound, value), with bound 0 for a lower and 1 for an upper bound;
 * it is matched exactly. The vectors of each node must have the same length.
 */
std::vector<int> findIndicesOfDifference(const std::vector<int>& child_var, const std::vector<int>& parent_var,
    const std::vector<int>& child_bound, const std::vector<int>& parent_bound,
    const std::vector<double>& child_value, const std::vector<double>& parent_value);

/// Tolerance within which a bound value of an integer variable is taken as an integer (see #integerBoundValue)
const double INTEGER_BOUND_EPS = 1e-6;

/// @brief The bound \p val (0: lower, 1: upper) of an integer variable as an exact integer:
/// rounded if within #INTEGER_BOUND_EPS of an integer, else ceil for a lower and floor for an upper bound
double integerBoundValue(const int bound, const double val);

/// @brief Set bound \p bound (0: lower, 1: upper) of integer column \p col of \p solver to \p val (as #integerBoundValue)
void addVarBound(OsiSolverInterface* solver, const int col, const int bound, const double val);

/// @brief Set bound \p bound of integer column \p col of \p solver to \p val and append the change (with the value as #integerBoundValue) to the three vectors
void addVarBound(OsiSolverInterface* solver, const int col, const int bound,
    const double val, std::vector<int>& fixed_var,
    std::vector<int>& fixed_bound, std::vector<double>& fixed_value);

/**
 * @brief Check that each bound change in \p fixed_var, \p fixed_bound, \p fixed_value holds in \p solver
 * (if \p isTrue) or does not hold (if not \p isTrue); calls #fail (throws VPCError) otherwise
 * @details A change holds when the solver's bound is at least as tight (a general integer may be branched on more than once).
 */
void checkBounds(const OsiSolverInterface* const solver, const std::vector<int>& fixed_var,
    const std::vector<int>& fixed_bound, const std::vector<double>& fixed_value,
    bool isTrue = true);

/// @brief Check that \p bound is 0 or 1 and that \p col is an integer column of \p solver; calls #fail otherwise
void checkColumnAndBound(const OsiSolverInterface* const solver, const int col, const int bound);

/// @brief Throw a VPCError for index \p idx out of range [0, \p size) (used by #subselectVector)
[[noreturn]] void throwIndexOutOfRange(const int idx, const size_t size);

/// @brief The elements of \p vec at \p indices, in that order; calls #fail for an index out of range
template <typename T>
inline std::vector<T> subselectVector(const std::vector<T>& vec, const std::vector<int>& indices) {
  std::vector<T> selectedElements;
  selectedElements.reserve(indices.size());
  for (const int idx : indices) {
    if (idx < 0 || idx >= static_cast<int>(vec.size())) {
      throwIndexOutOfRange(idx, vec.size());
    }
    selectedElements.push_back(vec[idx]);
  }
  return selectedElements;
} /* subselectVector */


/**
 * @brief Check whether \p terms are exactly the leaves of a full binary tree of variable bound branchings
 * @details Each term's changed_var / changed_bound / changed_value must list its branching decisions in the order
 * they were made from the root (as VPCEventHandler::saveInformationWithPrunes saves them). Then:
 *   - no term is an ancestor of another (or equal to it), and
 *   - repeatedly, at the deepest level, every term has a sibling: a term with the same variables and the same
 *     bounds and values except the last decision, which is the other side of the same dichotomy
 *     (x <= v versus x >= v + 1, with v an integer); the two are replaced by their parent.
 * Every bound value must be an integer (within 1e-9), or x <= v and x >= v + 1 would leave out the points in between.
 * An empty set of terms is not a full binary tree; one term with no decisions is (the root).
 * The common changes of a disjunction (Disjunction::common_changed_var etc.) are not part of \p terms;
 * a disjunction built as a full tree has none.
 * @param reason If not NULL and the check fails, set to why.
 */
bool isFullBinaryTree(const std::vector<DisjunctiveTerm>& terms, std::string* reason = NULL);
///@}
