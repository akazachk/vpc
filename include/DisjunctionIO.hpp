/**
 * @file DisjunctionIO.hpp
 * @brief Save a disjunction (its terms and the fields of the Disjunction base class) to a file and load it back,
 *   so a disjunction can be built once and reused (e.g., on a problem with a changed right-hand side)
 *
 * Follows the conventions of CutIO.hpp: plain text (gzip-compressed if the name ends in ".gz";
 * reading detects compression automatically), all doubles written with "%.17g" so they read back bit-for-bit identical,
 * a version number, and mandatory keywords in a fixed order.
 * Strings that may contain whitespace (names, term types) are written as one token by TokenIO::escapeString,
 * so they also read back exactly.
 *
 * Format (version 1); tokens are separated by whitespace:
 * \code
 * VPC_DISJ_FILE 1
 * INSTANCE <string>
 * NUM_COLS <n>
 * NAME <string>
 * ID <id>
 * NUM_TERMS <num_terms> NUM_PRUNED_TERMS <p> NUM_INFEASIBLE_TERMS <q> BUILT_AS_FULL_TREE <0|1>
 * BEST_OBJ <v> WORST_OBJ <v> INTEGER_OBJ <v> ROOT_OBJ <v>
 * INTEGER_SOL <k> <value_1> ... <value_k>
 * COMMON_CHANGED <k> <var_1> <bound_1> <value_1> ... <var_k> <bound_k> <value_k>
 * COMMON_INEQS <k>
 * INEQ <lb> <ub> <nnz> <index_1> <value_1> ... <index_nnz> <value_nnz>   (k INEQ lines)
 * NUM_TERM_RECORDS <t>
 * TERM <term_ind> TYPE <string> NAME <string> FEASIBLE <0|1> OBJ <v>   (t TERM blocks, each made of these lines)
 *   CHANGED <k> <var_1> <bound_1> <value_1> ... <var_k> <bound_k> <value_k>
 *   INEQS <k>
 *   INEQ ...   (k INEQ lines)
 *   BASIS 0  or  BASIS 1 <num_structural> <num_artificial> S<status of each structural> A<status of each artificial>
 *   BASIS_EXTENDED 0  or  BASIS_EXTENDED 1 <num_structural> <num_artificial> S<...> A<...>
 * END
 * \endcode
 * A <bound> is 0 (lower bound) or 1 (upper bound), as in DisjunctiveTerm::changed_bound; other values are refused.
 * Nothing may follow END.
 * Basis statuses are one character per variable: F (free), B (basic), U (at upper bound), L (at lower bound).
 * NUM_TERM_RECORDS is the size of Disjunction::terms, which need not equal Disjunction::num_terms.
 * Bases are optional (only CoinWarmStartBasis is supported); writing them can be turned off.
 */
#pragma once

#include <string>

class Disjunction;

/// @brief Header information stored in a disjunction file
struct DisjFileInfo {
  static constexpr int VERSION = 1;     ///< current file format version
  std::string instance;                 ///< instance name (written as an escaped string, so it reads back exactly)
  int num_cols = 0;                     ///< number of columns of the problem the disjunction was built for
}; /* DisjFileInfo */

/**
 * @brief Write \p disj to \p filename
 * @details Writes the fields of the Disjunction base class and all of Disjunction::terms;
 *   fields of derived classes (e.g., PartialBBDisjunction::data) are not written.
 *   Fails if a column index is outside [0, info.num_cols), if a changed bound is not 0 or 1,
 *   if the changed_* vectors of a term have different sizes,
 *   or if \p save_bases is true and a basis is not a CoinWarmStartBasis.
 * @return true on success; on failure, \p error_msg describes the problem
 */
bool writeDisjunctionToFile(const std::string& filename, const DisjFileInfo& info,
    const Disjunction& disj, std::string& error_msg, const bool save_bases = true);

/**
 * @brief Read a disjunction written by #writeDisjunctionToFile into \p disj
 * @details Replaces the fields of the Disjunction base class of \p disj (fields of derived classes are not changed).
 *   Checks the format version, that every column index is in [0, num_cols), that each basis has num_cols structurals,
 *   and that counts match. On failure, \p disj is not changed.
 * @return true on success; on failure, \p error_msg describes the problem
 */
bool readDisjunctionFromFile(const std::string& filename, DisjFileInfo& info,
    Disjunction& disj, std::string& error_msg);
