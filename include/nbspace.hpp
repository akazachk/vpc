/**
 * @file nbspace.hpp
 * @brief Methods related to working in the nonbasic space
 *
 * @author A. M. Kazachkov
 * @date 2019-02-20
 */
#pragma once

#include <vector>

// COIN-OR
#include <OsiSolverInterface.hpp>

// VPC
namespace VPCParametersNamespace {
  struct VPCParameters;
}

/**
 * @brief Whether the slack of nonbasic row \p row of \p solver is complemented from the row's lower bound
 *
 * In the complemented nonbasic space, the slack of a nonbasic row is
 *   (row activity - row lower bound)                       if this returns true, and
 *   (row upper bound - row activity) = (rhs - row activity) otherwise,
 * so that it is zero at the LP optimum of \p solver and nonnegative on the LP relaxation.
 *
 * 'G' rows are at their lower bound and 'L' rows at their upper bound.
 * A ranged ('R') row can be at either end; this is read from the basis status of \p solver,
 * the same way as the direction of the slack's ray and its reduced cost (isNonBasicUBSlack).
 * 'E' rows keep (rhs - row activity) (the slack is zero at every feasible point, so either choice is valid).
 * 'N' (free) rows are treated like 'L' rows with rhs 0, as before; a free row should not be nonbasic.
 * A ranged row whose slack is nonbasic but at neither bound (free or superbasic) is treated as at its upper bound.
 */
bool isSlackComplementedFromRowLower(const OsiSolverInterface* const solver, const int row);

/**
 * @brief Whether \p row is a ranged row whose slack is nonbasic at the row's lower bound at the LP optimum of \p solver
 *
 * For such a row, the complemented slack is (row activity - row lower bound),
 * whereas VPC's usual slack (rhs - row activity) is measured from the row upper bound.
 */
bool isRangedRowAtLower(const OsiSolverInterface* const solver, const int row);

/**
 * @brief Convert optimal solution to \p tmpSolver into a sparse point in the complemented nonbasic space
 *
 * Complemented space = nonbasic variables at their upper bound are flipped.
 * In other words, in this space, the LP solution is the origin.
 *
 * Assumed to be on the same set of variables.
 * We also need that the right-hand side of the original solver remains unchanged (except the bounds).
 */
void setCompNBCoorPoint(CoinPackedVector& vec, double& objViolation,
    const VPCParametersNamespace::VPCParameters& params,
    const OsiSolverInterface* const tmpSolver,
    const OsiSolverInterface* const origSolver,
    const std::vector<int>& nonBasicVarIndex,
    const std::vector<double>& nonBasicReducedCost, const int deletedVar = -1);

/**
 * @details Note that we may have deleted a variable to get to tmpSolver
 * In that case, tmpNBVar is in the space of tmpSolver
 */
void setCompNBCoorRay(CoinPackedVector& vec, const double* ray, double& objViolation, double& scale,
    const VPCParametersNamespace::VPCParameters& params, const OsiSolverInterface* const tmpSolver,
    const OsiSolverInterface* const origSolver,
    const std::vector<int>& rowOfOrigNBVar,
    const std::vector<int>& nonBasicVarIndex,
    const std::vector<double>& nonBasicReducedCost,
    const int tmpNBVar, const int deletedVar = -1,
    const bool rayNeedsCalculation = false);

/**
 * @brief Puts currColValue (necessary to provide) into complemented nonbasic space form
 *
 * Complemented space = nonbasic variables at their upper bound are flipped.
 * In other words, in this space, the LP solution is the origin.
 *
 * Assumed to be for the same set of variables as in originalSolver.
 * We also need that the right-hand side of the original solver remains unchanged (except the bounds).
 */
void setCompNBCoor(CoinPackedVector& vec, double& objViolation,
    const VPCParametersNamespace::VPCParameters& params,
    const double* const currColValue, const double* const currSlackValue,
    const OsiSolverInterface* const origSolver,
    const std::vector<int>& nonBasicVarIndex,
    const std::vector<double>& nonBasicReducedCost, const int deletedVar = -1);

/**
 * @brief Set current cut by converting it from nonbasic coeffs given in coeff
 */
void setCutFromNBCoefficients(OsiRowCut* const cut,
    const std::vector<int>& nonZeroColIndex, const double* const coeff,
    const double beta, const OsiSolverInterface* const solver,
    const std::vector<int> &nonBasicVarIndex, const bool inCompSpace,
    const double EPS);
