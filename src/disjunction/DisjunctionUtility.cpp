/**
 * @file DisjunctionUtility.cpp
 * @brief See DisjunctionUtility.hpp
 */
#include "DisjunctionUtility.hpp"

#include <algorithm> // sort
#include <cerrno> // errno
#include <cstdlib> // mkstemps
#include <cstring> // strerror
#include <fstream>
#include <limits> // numeric_limits
#include <cmath> // abs, ceil, floor, round
#include <set>
#include <tuple>
#include <stdexcept> // invalid_argument, logic_error
#include <unistd.h> // close
#include <utility> // pair

// COIN-OR
#include <CoinPackedMatrix.hpp>
#include <OsiSolverInterface.hpp>

// Project files
#include "Disjunction.hpp" // DisjunctiveTerm
#include "utility.hpp"
#include "VPCError.hpp" // fail, verify

namespace {
/// Equal up to #isVal, or identical (so that two infinite bounds compare equal)
inline bool sameValue(const double val1, const double val2) {
  return (val1 == val2) || isVal(val1, val2);
}
} // namespace

/**
 * @details Compares the row-wise constraint matrices of the two solvers entry by entry (up to #isVal).
 * The order of the entries within a row does not matter.
 *
 * If \p multipliers is provided, rows whose multiplier is zero are skipped (they have no effect when a cut is
 * parameterized with these multipliers). The multipliers are intended to be those for one disjunctive term,
 * which has at least as many rows plus columns as the two base instances being compared.
 *
 * @return False if either pointer is null, either solver has no matrix, the dimensions differ,
 * or a (considered) row differs.
 */
bool sameCoefficientMatrix(const OsiSolverInterface* solver1, const OsiSolverInterface* solver2,
                           const std::vector<double>* multipliers) {
  if (!solver1 || !solver2) {
    std::cerr << "Error: One or both solver pointers are null." << std::endl;
    return false;
  }

  const CoinPackedMatrix* matrix1 = solver1->getMatrixByRow();
  const CoinPackedMatrix* matrix2 = solver2->getMatrixByRow();
  if (!matrix1 || !matrix2) {
    std::cerr << "Error: One or both solvers have no constraint matrix." << std::endl;
    return false;
  }

  const int num_rows = matrix1->getNumRows();
  if (num_rows != matrix2->getNumRows() || matrix1->getNumCols() != matrix2->getNumCols()) {
    return false;
  }

  if (multipliers
      && multipliers->size() < static_cast<size_t>(num_rows) + static_cast<size_t>(matrix1->getNumCols())) {
    error_msg(errorstring,
        "sameCoefficientMatrix: the number of multipliers (%zu) should be at least the number of rows plus columns in each matrix (%d + %d).\n",
        multipliers->size(), num_rows, matrix1->getNumCols());
    throw std::invalid_argument(errorstring);
  }

  const int* rowStart1 = matrix1->getVectorStarts();
  const int* rowStart2 = matrix2->getVectorStarts();
  const int* rowLength1 = matrix1->getVectorLengths();
  const int* rowLength2 = matrix2->getVectorLengths();
  const int* indices1 = matrix1->getIndices();
  const int* indices2 = matrix2->getIndices();
  const double* elements1 = matrix1->getElements();
  const double* elements2 = matrix2->getElements();

  std::vector<std::pair<int, double> > row1, row2;
  for (int row = 0; row < num_rows; ++row) {
    // Skip rows that do not have an effect on parameterizing the cut
    if (multipliers && isZero((*multipliers)[row])) {
      continue;
    }

    if (rowLength1[row] != rowLength2[row]) {
      return false; // different number of nonzeros in a row
    }

    row1.clear();
    row2.clear();
    for (int k = 0; k < rowLength1[row]; ++k) {
      row1.emplace_back(indices1[rowStart1[row] + k], elements1[rowStart1[row] + k]);
      row2.emplace_back(indices2[rowStart2[row] + k], elements2[rowStart2[row] + k]);
    }
    std::sort(row1.begin(), row1.end());
    std::sort(row2.begin(), row2.end());
    for (int k = 0; k < rowLength1[row]; ++k) {
      if (row1[k].first != row2[k].first || !isVal(row1[k].second, row2[k].second)) {
        return false; // different column index or coefficient value
      }
    }
  }

  return true;
} /* sameCoefficientMatrix */

/**
 * @details Compares the objective coefficients (up to #isVal).
 * The objective sense and offset are not compared.
 */
bool sameObjective(const OsiSolverInterface* solver1, const OsiSolverInterface* solver2) {
  if (!solver1 || !solver2) {
    std::cerr << "Error: One or both solver pointers are null." << std::endl;
    return false;
  }

  if (solver1->getNumCols() != solver2->getNumCols()) {
    return false;
  }

  const double* obj1 = solver1->getObjCoefficients();
  const double* obj2 = solver2->getObjCoefficients();
  for (int col = 0; col < solver1->getNumCols(); ++col) {
    if (!isVal(obj1[col], obj2[col])) {
      return false;
    }
  }

  return true;
} /* sameObjective */

/**
 * @details Compares the row (constraint) and column (variable) lower and upper bounds (up to #isVal;
 * infinite bounds compare equal).
 */
bool sameBounds(const OsiSolverInterface* solver1, const OsiSolverInterface* solver2) {
  if (!solver1 || !solver2) {
    std::cerr << "Error: One or both solver pointers are null." << std::endl;
    return false;
  }

  if (solver1->getNumRows() != solver2->getNumRows()
      || solver1->getNumCols() != solver2->getNumCols()) {
    return false;
  }

  const double* rowLower1 = solver1->getRowLower();
  const double* rowUpper1 = solver1->getRowUpper();
  const double* rowLower2 = solver2->getRowLower();
  const double* rowUpper2 = solver2->getRowUpper();
  for (int row = 0; row < solver1->getNumRows(); ++row) {
    if (!sameValue(rowLower1[row], rowLower2[row]) || !sameValue(rowUpper1[row], rowUpper2[row])) {
      return false;
    }
  }

  const double* colLower1 = solver1->getColLower();
  const double* colUpper1 = solver1->getColUpper();
  const double* colLower2 = solver2->getColLower();
  const double* colUpper2 = solver2->getColUpper();
  for (int col = 0; col < solver1->getNumCols(); ++col) {
    if (!sameValue(colLower1[col], colLower2[col]) || !sameValue(colUpper1[col], colUpper2[col])) {
      return false;
    }
  }

  return true;
} /* sameBounds */

/**
 * @details Reads the solution as #getSolFromFile(const char*, std::vector<double>&) does
 * (lines "varname value"; lines starting with # or * are comments).
 * If \p obj_val is not nullptr, it is set to the value on the last line starting with "# Objective value ="
 * that can be read (as in spkelle2/vpc); otherwise it is set to NaN, but callers should use the return value,
 * since a NaN check is unreliable with -ffast-math.
 *
 * @return True if \p obj_val is not nullptr and an objective value was read.
 */
bool getSolFromFile(
    ///> [in] File with lines "varname value" (space-separated) and comments starting with # or *.
    const char* filename,
    ///> [out] Solution is stored here.
    std::vector<double>& sol,
    ///> [out] Objective value, if not nullptr and the objective value is in the file.
    double* obj_val) {
  if (obj_val) {
    *obj_val = std::numeric_limits<double>::quiet_NaN();
  }
  getSolFromFile(filename, sol);
  if (!filename || !obj_val) {
    return false;
  }

  std::ifstream infile(filename);
  if (!infile.is_open()) {
    return false;
  }
  bool found = false;
  const std::string prefix = "# Objective value =";
  std::string line;
  while (std::getline(infile, line)) {
    if (line.compare(0, prefix.size(), prefix) != 0) {
      continue;
    }
    try {
      *obj_val = std::stod(line.substr(prefix.size()));
      found = true;
    } catch (std::exception& e) {
      warning_msg(warnstring,
          "Could not read objective value. String is %s.\n",
          line.c_str());
    }
  }
  return found;
} /* getSolFromFile (with objective value) */

/**
 * @details Same as #createTmpFilename(std::string&, const std::string), which is called when \p tmp_folder
 * is empty (so the file is /tmp/tmpvpcXXXXXX followed by \p add_ext), except that the file is created in
 * \p tmp_folder. The name is unique (mkstemps): the file is created empty, with its extension, to reserve
 * the name, and its descriptor is closed. It is not deleted: a caller that writes to \p f_name overwrites it,
 * and should remove it when done.
 *
 * Throws std::logic_error if the file cannot be created (for example, if \p tmp_folder does not exist).
 */
void createTmpFilename(std::string& f_name,
    const std::string add_ext, const std::string tmp_folder) {
  if (tmp_folder.empty()) {
    createTmpFilename(f_name, add_ext);
    return;
  }

  std::string folder = tmp_folder;
  while (folder.size() > 1 && folder.back() == '/') {
    folder.pop_back();
  }
  const std::string template_str = folder + (folder == "/" ? "" : "/") + "tmpvpcXXXXXX" + add_ext;
  std::vector<char> template_name(template_str.begin(), template_str.end());
  template_name.push_back('\0');

  const int fd = mkstemps(template_name.data(), static_cast<int>(add_ext.size()));
  if (fd == -1) {
    error_msg(errorstring,
        "Could not generate temp file %s with error %s.\n",
        template_str.c_str(), strerror(errno));
    throw std::logic_error(errorstring);
  }
  close(fd); // the name is reserved; the file is written to (by name) later

  f_name = template_name.data();
} /* createTmpFilename (in folder) */

/********************************************************************************
 * Building a disjunction as the leaves of a full binary tree
 ********************************************************************************/

/**
 * @details Ported from spkelle2/vpc (theme A of the port); arguments are now passed by const reference.
 */
std::vector<int> findIndicesOfDifference(const std::vector<int>& child_var, const std::vector<int>& parent_var,
    const std::vector<int>& child_bound, const std::vector<int>& parent_bound,
    const std::vector<double>& child_value, const std::vector<double>& parent_value) {
  verify(child_var.size() == child_bound.size() && child_var.size() == child_value.size(),
      "findIndicesOfDifference: the child's bound changes have vectors of different lengths.");
  verify(parent_var.size() == parent_bound.size() && parent_var.size() == parent_value.size(),
      "findIndicesOfDifference: the parent's bound changes have vectors of different lengths.");
  std::vector<int> indices;
  for (int i = 0; i < static_cast<int>(child_var.size()); i++) {
    bool found = false;
    for (int j = 0; j < static_cast<int>(parent_var.size()); j++) {
      if (child_var[i] == parent_var[j] && child_bound[i] == parent_bound[j] && child_value[i] == parent_value[j]) {
        found = true;
        break;
      }
    }
    if (!found) {
      indices.push_back(i);
    }
  }
  return indices;
} /* findIndicesOfDifference */

/**
 * @details For an integer variable, x >= v is the same as x >= ceil(v), and x <= v the same as x <= floor(v);
 * a value within #INTEGER_BOUND_EPS of an integer is taken as that integer (e.g., 2.9999999 and 3.0000001 are 3).
 */
double integerBoundValue(const int bound, const double val) {
  if (std::abs(val) >= 1e15) { // infinite bound or too large to round reliably; leave it as is
    return val;
  }
  const double rounded = std::round(val);
  if (std::abs(val - rounded) <= INTEGER_BOUND_EPS) {
    return rounded;
  }
  return (bound <= 0) ? std::ceil(val) : std::floor(val);
} /* integerBoundValue */

void addVarBound(OsiSolverInterface* solver, const int col, const int bound, const double val) {
  checkColumnAndBound(solver, col, bound);
  const double int_val = integerBoundValue(bound, val);
  if (bound <= 0) {
    solver->setColLower(col, int_val);
  } else {
    solver->setColUpper(col, int_val);
  }
} /* addVarBound */

void addVarBound(OsiSolverInterface* solver, const int col, const int bound,
    const double val, std::vector<int>& fixed_var,
    std::vector<int>& fixed_bound, std::vector<double>& fixed_value) {
  addVarBound(solver, col, bound, val);
  fixed_var.push_back(col);
  fixed_bound.push_back(bound);
  fixed_value.push_back(integerBoundValue(bound, val));
} /* addVarBound (and record the change) */

void checkBounds(const OsiSolverInterface* const solver, const std::vector<int>& fixed_var,
    const std::vector<int>& fixed_bound, const std::vector<double>& fixed_value,
    bool isTrue) {
  verify((fixed_var.size() == fixed_bound.size()) && (fixed_bound.size() == fixed_value.size()),
      "checkBounds: fixed_var, fixed_bound, and fixed_value must have the same size.");
  for (int idx = 0; idx < static_cast<int>(fixed_var.size()); idx++) {
    const int col = fixed_var[idx];
    const int bound = fixed_bound[idx];
    checkColumnAndBound(solver, col, bound);
    const double val = integerBoundValue(bound, fixed_value[idx]); // as addVarBound sets it
    // Satisfied rather than equal, because a general integer may be branched on more than once
    const bool holds = (bound <= 0) ? (solver->getColLower()[col] >= val) : (solver->getColUpper()[col] <= val);
    if (holds != isTrue) {
      fail("checkBounds: bound " + std::to_string(bound) + " of column " + std::to_string(col)
          + " (value " + stringValue(val, "%g") + ") is " + (isTrue ? "not " : "")
          + "already applied in the solver, contrary to what is expected.");
    }
  }
} /* checkBounds */

void checkColumnAndBound(const OsiSolverInterface* const solver, const int col, const int bound) {
  verify(bound == 0 || bound == 1, "checkColumnAndBound: bound must be 0 or 1, not " + std::to_string(bound) + ".");
  verify(0 <= col && col < solver->getNumCols(), "checkColumnAndBound: " + std::to_string(col) + " is not a column index.");
  verify(solver->isInteger(col), "checkColumnAndBound: column " + std::to_string(col) + " is not an integer variable.");
} /* checkColumnAndBound */

void throwIndexOutOfRange(const int idx, const size_t size) {
  fail("subselectVector: index " + std::to_string(idx) + " is out of range for a vector of size " + std::to_string(size) + ".");
} /* throwIndexOutOfRange */

namespace {
/// One branching decision (column, bound: 0 lower / 1 upper, value); values are compared exactly
typedef std::tuple<int, int, double> BranchDecision;
typedef std::vector<BranchDecision> BranchPath;

/// Readable form of a path, e.g., "(x3 <= 0; x5 >= 1)"
std::string pathToString(const BranchPath& path) {
  std::string str = "(";
  for (int i = 0; i < static_cast<int>(path.size()); i++) {
    if (i > 0) {
      str += "; ";
    }
    str += "x" + std::to_string(std::get<0>(path[i])) + (std::get<1>(path[i]) <= 0 ? " >= " : " <= ")
        + stringValue(std::get<2>(path[i]), "%g");
  }
  return str + ")";
} /* pathToString */
} // namespace

/**
 * @details Rewritten from spkelle2/vpc (PartialBBDisjunction::isFullBinaryTree, 765904a, moved in 6195286).
 * Differences: returns false (with a reason) instead of throwing; compares values as well as variables and bounds;
 * requires the siblings' last decisions to be on the same variable, one x <= v and the other x >= v + 1;
 * requires that exactly the root is left after merging siblings (so, e.g., a forest of two trees is refused).
 */
bool isFullBinaryTree(const std::vector<DisjunctiveTerm>& terms, std::string* reason) {
  std::string why;
  bool ok = true;
  // Collect the paths, by depth
  std::vector<std::set<BranchPath> > paths_at_depth;
  for (int t = 0; ok && t < static_cast<int>(terms.size()); t++) {
    const DisjunctiveTerm& term = terms[t];
    if (term.changed_var.size() != term.changed_bound.size() || term.changed_var.size() != term.changed_value.size()) {
      why = "term " + std::to_string(t) + " has changed_var, changed_bound, and changed_value of different lengths";
      ok = false;
      break;
    }
#ifdef USE_COIN
    if (!term.ineqs.empty()) {
      why = "term " + std::to_string(t) + " has inequalities that are not variable bounds";
      ok = false;
      break;
    }
#endif
    BranchPath path;
    for (int i = 0; i < static_cast<int>(term.changed_var.size()); i++) {
      if (term.changed_bound[i] != 0 && term.changed_bound[i] != 1) {
        why = "term " + std::to_string(t) + " has a bound that is neither 0 (lower) nor 1 (upper)";
        ok = false;
        break;
      }
      // Siblings are x <= v and x >= v + 1, which cover every integer point only when v is an integer
      const double val = term.changed_value[i];
      if (!(std::abs(val - std::round(val)) <= 1e-9)) {
        why = "term " + std::to_string(t) + " has a bound value that is not an integer (" + stringValue(val, "%.12g")
            + " on x" + std::to_string(term.changed_var[i]) + ")";
        ok = false;
        break;
      }
      path.push_back(BranchDecision(term.changed_var[i], term.changed_bound[i], val));
    }
    if (!ok) {
      break;
    }
    if (paths_at_depth.size() <= path.size()) {
      paths_at_depth.resize(path.size() + 1);
    }
    if (!paths_at_depth[path.size()].insert(path).second) {
      why = "term " + std::to_string(t) + " " + pathToString(path) + " appears twice";
      ok = false;
    }
  }
  if (ok && terms.empty()) {
    why = "there are no terms";
    ok = false;
  }

  // No term may be an ancestor of another (compare each term with the prefixes of the deeper terms)
  for (int depth = static_cast<int>(paths_at_depth.size()) - 1; ok && depth > 0; depth--) {
    for (const BranchPath& path : paths_at_depth[depth]) {
      for (int len = 0; len < depth; len++) {
        const BranchPath prefix(path.begin(), path.begin() + len);
        if (paths_at_depth[len].count(prefix) > 0) {
          why = "term " + pathToString(prefix) + " contains term " + pathToString(path);
          ok = false;
          break;
        }
      }
      if (!ok) {
        break;
      }
    }
  }

  // Merge siblings from the deepest level up; a parent created this way must not be a term already
  for (int depth = static_cast<int>(paths_at_depth.size()) - 1; ok && depth > 0; depth--) {
    std::set<BranchPath>& level = paths_at_depth[depth];
    while (!level.empty()) {
      const BranchPath path = *level.begin();
      level.erase(level.begin());
      const BranchDecision& last = path.back();
      // The other side of x <= v is x >= v + 1, and of x >= v it is x <= v - 1
      const int sib_bound = 1 - std::get<1>(last);
      const double sib_value = (std::get<1>(last) == 1) ? std::get<2>(last) + 1. : std::get<2>(last) - 1.;
      BranchPath sibling = path;
      sibling.back() = BranchDecision(std::get<0>(last), sib_bound, sib_value);
      if (level.erase(sibling) == 0) {
        why = "term " + pathToString(path) + " has no sibling " + pathToString(sibling);
        ok = false;
        break;
      }
      const BranchPath parent(path.begin(), path.end() - 1);
      if (!paths_at_depth[depth - 1].insert(parent).second) {
        why = "parent " + pathToString(parent) + " of term " + pathToString(path) + " is also a term";
        ok = false;
        break;
      }
    }
  }
  if (ok && (paths_at_depth.empty() || paths_at_depth[0].size() != 1)) {
    why = "merging siblings does not end at a single root";
    ok = false;
  }

  if (!ok && reason) {
    *reason = why;
  }
  return ok;
} /* isFullBinaryTree */
