/**
 * @file DisjunctionUtility.hpp
 * @brief Helper functions used when a disjunction (or its cuts) is reused on a related instance,
 * such as comparing the data of two solvers and reading the objective value from a solution file,
 * and creating temporary files in a chosen folder.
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

/// @brief Retrieve solution from a file \p filename, and the objective value into \p obj_val (if not nullptr)
/// from the (last) line "# Objective value = <value>"
/// @return Whether an objective value was read; callers should test this rather than check \p obj_val for NaN
/// (NaN checks are unreliable with -ffast-math, which the Makefile uses)
bool getSolFromFile(const char* filename, std::vector<double>& sol, double* obj_val);

/// @brief Create temporary filename in folder \p tmp_folder (or in /tmp if \p tmp_folder is empty)
void createTmpFilename(std::string& f_name, const std::string add_ext, const std::string tmp_folder);
