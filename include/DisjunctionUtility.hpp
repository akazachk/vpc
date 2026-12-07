/**
 * @file DisjunctionUtility.hpp
 * @brief Helper functions used when a disjunction (or its cuts) is reused on a related instance,
 * such as comparing the data of two solvers.
 *
 * These are kept out of include/common/utility.hpp so that the common files stay unchanged.
 * Names and signatures follow those in spkelle2/vpc, so that code written against that fork keeps compiling
 * (with this header included in addition to utility.hpp).
 */
#pragma once

#include <string>
#include <vector>

class OsiSolverInterface;

/// @brief Check if two solvers have the same coefficient matrix,
/// considering only rows with nonzero multipliers if \p multipliers is provided
bool sameCoefficientMatrix(const OsiSolverInterface* solver1, const OsiSolverInterface* solver2,
                           const std::vector<double>* multipliers = nullptr);

/// @brief Check if two solvers have the same objective coefficients
bool sameObjective(const OsiSolverInterface* solver1, const OsiSolverInterface* solver2);

/// @brief Check if two solvers have the same constraint and variable bounds
bool sameBounds(const OsiSolverInterface* solver1, const OsiSolverInterface* solver2);
