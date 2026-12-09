/**
 * @file CutHelper.hpp
 * @author A. M. Kazachkov
 * @date 2019-02-20
 */
#pragma once
#include <cstdint> // uint64_t
#include <cstdio> // snprintf
#include <cstring> // memcpy
#include <limits>
#include <string>
#include <vector>

class CoinPackedVector;
class CoinPackedVectorBase;
class OsiRowCut;
class OsiCuts;
class OsiSolverInterface;

/// @brief 
void setOsiRowCut(OsiRowCut* const cut, const std::vector<int>& nonZeroColIndex,
    const int num_coeff, const double* coeff, const double rhs,
    const double EPS);

/**
 * @brief Check that a double is finite (not NaN and not +/- infinity)
 * @details Reads the exponent bits instead of using std::isfinite,
 * because the code is built with -ffast-math, under which the compiler may assume that
 * no value is NaN or infinite and fold std::isfinite / std::isnan to a constant.
 */
inline bool isFiniteValue(const double val) {
  std::uint64_t bits;
  std::memcpy(&bits, &val, sizeof(bits));
  return ((bits >> 52) & 0x7FF) != 0x7FF; // all exponent bits set means NaN or infinity
} /* isFiniteValue */

/**
 * @brief Check that a cut's coefficients and right-hand side are finite (no NaN or infinity)
 *
 * Does not need a solver, so it can be used before a cut is passed to one (e.g., in the Gurobi user cut callback).
 *
 * @param num_el  number of nonzero coefficients
 * @param ind     column index of each coefficient (may be NULL; then positions are reported instead)
 * @param vals    coefficients
 * @param rhs     right-hand side
 * @param reason  if not NULL and the cut is not finite, set to a message naming the first non-finite entry
 * @return true if every coefficient and the right-hand side are finite
 */
inline bool isCutFinite(const int num_el, const int* const ind, const double* const vals,
    const double rhs, std::string* const reason = NULL) {
  char buf[128];
  for (int i = 0; i < num_el; i++) {
    if (!isFiniteValue(vals[i])) {
      if (reason) {
        if (ind) {
          std::snprintf(buf, sizeof(buf), "coefficient of column %d is %g", ind[i], vals[i]);
        } else {
          std::snprintf(buf, sizeof(buf), "coefficient %d is %g", i, vals[i]);
        }
        *reason = buf;
      }
      return false;
    }
  }
  if (!isFiniteValue(rhs)) {
    if (reason) {
      std::snprintf(buf, sizeof(buf), "right-hand side is %g", rhs);
      *reason = buf;
    }
    return false;
  }
  return true;
} /* isCutFinite */

/** @brief Clean cut coefficients and check if the cut is good */
int cleanCut(OsiRowCut* const cut,
    const OsiSolverInterface* const solver,
    const double EPS_COEFF,
    const double MAX_DYN,
    const int MIN_SUP_THRESH,
    const int MAX_SUP_ABS,
    const double MAX_SUP_REL,
    const double MIN_VIOL_ABS,
    const double MIN_VIOL_REL,
    const double MIN_ABS_COEFF, 
    const double MAX_ABS_COEFF, 
    const double EPS, 
    const bool checkViolation);

/** @brief Check whether the LP solution is cut away by a minimum amount **/
bool badViolation(const OsiRowCut* const cut, const OsiSolverInterface* const solver, const double min_viol_abs, const double min_viol_rel);

/** @brief Decide if two rows are the same */
int isRowDifferent(const CoinPackedVectorBase* const cut1Vec, const double cut1rhs,
    const CoinPackedVectorBase* const cut2Vec, const double cut2rhs, const double EPS);

/** @brief Determine parallelism; two vectors are parallel iff u.v/|u|*|v| = 1 */
double getParallelism(const CoinPackedVectorBase& vec1, const CoinPackedVectorBase& vec2);
/** @brief Determine parallelism; two vectors are parallel iff u.v/|u|*|v| = 1 */
double getParallelism(const CoinPackedVectorBase& vec1, const int numElem, const double* vec2);
/** @brief Determine parallelism; two vectors are parallel iff u.v/|u|*|v| = 1 */
double getParallelism(const int numElem, const double* vec1, const double* vec2);
/// @brief Determine orthogonality; 1 - #getParallelism(const CoinPackedVectorBase&, const CoinPackedVectorBase&)
double getOrthogonality(const CoinPackedVectorBase& vec1, const CoinPackedVectorBase& vec2);
/// @brief Determine orthogonality; 1 - #getParallelism(const CoinPackedVectorBase&, const int, const double*)
double getOrthogonality(const CoinPackedVectorBase& vec1, const int numElem, const double* vec2);
/// @brief Determine orthogonality; 1 - #getParallelism(const int, const double*, const double*)
double getOrthogonality(const int numElem, const double* vec1, const double* vec2);

/** @brief Check whether a cut is duplicate or too orthogonal to a previous cut in the collection */
int howDuplicate(const OsiCuts& cuts, const OsiRowCut& tmpCut,
    const int startIndex, int& duplicateCutIndex, int& minOrthoIndex,
    double& minOrtho, const double MIN_ORTHO, const double EPS);
