/**
 * @file eigen.hpp
 * @author A. M. Kazachkov
 * @date 2023-08-04
 * @brief Farkas certificate from the optimal basis of a term LP, with the Eigen library (only with the build flag USE_EIGEN)
 *
 * Ported from akazachk/strengthening@2a93eb6 (include/eigen.hpp, src/utility/eigen.cpp),
 * keeping only what #getCertificate needs (computeRank and the dense matrix helpers are left out).
 */
#pragma once

#include <cstdio> // FILE
#include <vector>

// Project files
#include "CutCertificate.hpp" // TermCutCertificate and CutCertificate

// COIN-OR files
class OsiSolverInterface;

#ifdef USE_EIGEN
/// @brief Solve for the multipliers on the nonbasic rows \p rows and nonbasic columns \p cols of \p solver that give the cut coefficients; returns false if the linear system could not be solved
bool calculateCertificateEigen(
    TermCutCertificate& v,
    const int num_elem,
    const int* const indices,
    const double* const elements,
    OsiSolverInterface* const solver,
    const std::vector<int>& rows,
    const std::vector<int>& cols,
    FILE* const logfile);
#endif // USE_EIGEN
