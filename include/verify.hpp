/**
 * @file verify.hpp
 * @author A. M. Kazachkov
 * @date 2023-08-04
 * @brief Rebuild a cut from its Farkas certificate and check the certificate
 *
 * Certificates are laid out as described in CutCertificate.hpp.
 * Ported from akazachk/strengthening@2a93eb6 (include/verify.hpp, src/utility/verify.cpp),
 * with the common inequalities of a disjunction added to the row order and the right-hand side added.
 */
#pragma once

#include <cstdio> // FILE
#include <vector>

// COIN-OR files
class OsiSolverInterface;

// Project files
#include "CutCertificate.hpp" // TermCutCertificate and CutCertificate
class Disjunction;

/// @brief Take dot product of certificate \p v with \p term_solver rows to find resulting cut coefficients
void getCutFromCertificate(
    std::vector<double>& alpha,
    const TermCutCertificate& v,
    const OsiSolverInterface* const term_solver);

/// @brief Take dot product of certificate \p v with \p solver rows and \p disj term inequalities to find resulting cut coefficients
void getCutFromCertificate(
    std::vector<double>& alpha,
    const TermCutCertificate& v,
    const int term_ind,
    const Disjunction* const disj,
    const OsiSolverInterface* const solver);

/// @brief Right-hand side implied by certificate \p v on the rows and column bounds of \p term_solver (minus infinity if it implies none)
double getRhsFromCertificate(
    const TermCutCertificate& v,
    const OsiSolverInterface* const term_solver,
    const double EPS = 1e-12);

/// @brief Right-hand side implied by certificate \p v on the rows of \p solver and the disjunctive rows of term \p term_ind of \p disj
double getRhsFromCertificate(
    const TermCutCertificate& v,
    const int term_ind,
    const Disjunction* const disj,
    const OsiSolverInterface* const solver,
    const double EPS = 1e-12);

/// @brief Count number of times (and by how much) the original cut coefficients are different from those calculated using the certificate \p v
void checkCut(
    int& num_errors, double& total_diff,
    const std::vector<double>& cut_coeff,
    const TermCutCertificate& v,
    const int term_ind,
    const Disjunction* const disj,
    const OsiSolverInterface* const solver,
    const double EPS = 1e-3);

/// @brief Verify that the certificate yields the same cut coefficients as the original cut (wrapper for #checkCut)
int checkCutHelper(
    const std::vector<double>& cut_coeff,
    const TermCutCertificate& v,
    const int term_ind,
    const Disjunction* const disj,
    const OsiSolverInterface* const solver,
    FILE* const logfile,
    bool* const should_continue = NULL);
