/**
 * @file CutCertificate.hpp
 * @brief Farkas certificate of a disjunctive cut: one vector of multipliers per disjunctive term
 *
 * For term t of a disjunction and a cut alpha x >= beta, the certificate v^t is a vector of multipliers on the rows of the term's LP
 * (built by #getTermSolverForCertificate in strengthen.hpp), in this order:
 *   1. the m rows of the original solver;
 *   2. one row per bound change common to all terms (Disjunction::common_changed_var),
 *      written as x_j >= val (lower bound) or -x_j >= -val (upper bound);
 *   3. one row per inequality common to all terms (Disjunction::common_ineqs);
 *   4. one row per bound change of the term (DisjunctiveTerm::changed_var), written as in 2;
 *   5. one row per inequality of the term (DisjunctiveTerm::ineqs);
 *   6. the n column bounds of the original solver (positive on a lower bound, negative on an upper bound).
 * Rows 2-5 together are the "disjunctive rows" of the term.
 * The multipliers satisfy alpha = (rows 1-5)^T v^t[rows] + v^t[column bounds], and the implied right-hand side,
 * #getRhsFromCertificate in verify.hpp, is at least beta when the cut is valid for the term.
 * The certificate of a term with no certificate (e.g., an infeasible term) is an empty vector.
 *
 * Ported from akazachk/strengthening@2a93eb6 (include/CutCertificate.hpp), with the row order made explicit.
 */
#pragma once

#include <vector>

/// Farkas multipliers for one disjunctive term: [multiplier], in the row order described in CutCertificate.hpp
using TermCutCertificate = std::vector<double>;
/// Farkas multipliers for every term of a disjunction: [term][multiplier]
using CutCertificate = std::vector<TermCutCertificate>;
