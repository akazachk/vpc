/**
 * @file CutIO.hpp
 * @brief Save cuts to a file and load them back, so cuts can be generated once and reused across experiments
 *
 * The file is plain text (gzip-compressed if the name ends in ".gz"; reading detects compression automatically).
 * All doubles are written with "%.17g", so they read back bit-for-bit identical.
 *
 * Format (version 2); tokens are separated by whitespace, keywords are mandatory and appear in this order:
 * \code
 * VPC_CUT_FILE 2
 * INSTANCE <name>
 * NUM_COLS <n>
 * LP_OBJ <value>
 * NUM_ROUNDS <r>
 * ROUND <round_ind> NUM_CUTS <m> DISJ_TERMS <k> VPC_ROUND <0|1> NUM_DISJ <d> BEST_DISJ_OBJ <v> WORST_DISJ_OBJ <v>
 *   ROOT_OBJ <v> NUM_ROOT_BOUNDS_CHANGED <c> EXIT_REASON <name> GEN_TIME <seconds>
 *   NUM_STATS <s> <stat_name_1> <stat_value_1> ... <stat_name_s> <stat_value_s>
 * CUT <cut_type> <obj_type> <lb> <ub> <nnz> <index_1> <value_1> ... <index_nnz> <value_nnz>
 * ... (m CUT lines per round, r ROUND blocks)
 * END
 * \endcode
 * Each ROUND record is written on one line, followed by its CUT lines, one per cut.
 * A cut represents lb <= sum_j value_j x_{index_j} <= ub (VPCs have ub = +infinity).
 * The named statistics hold any other per-round information (e.g., number of objectives tried, partial tree size);
 * this module does not interpret them.
 * VPC_ROUND is 1 for a round in which VPCs were generated (or tried), 0 for a round with only GMICs (#79).
 * Version 1 files, which have no VPC_ROUND, are still read: a round counts as a VPC round there
 * if DISJ_TERMS is not 0 or it has cuts.
 * Counts are checked on reading (NUM_DISJ and NUM_ROOT_BOUNDS_CHANGED in [0, INT_MAX], DISJ_TERMS within int),
 * and a cut that repeats a column index is rejected.
 */
#pragma once

#include <string>
#include <utility> // pair
#include <vector>

class OsiCuts;

/// @brief Information about one round of cuts stored in a cut file
struct CutFileRoundInfo {
  int num_disj_terms = 0;               ///< number of disjunctive terms requested for this round
  bool vpc_round = false;               ///< whether VPCs were generated (or tried) in this round; false for a GMIC-only round
  int num_disj = 0;                     ///< number of disjunctions used in this round
  double best_disj_obj = 0.;            ///< best disjunctive bound in this round
  double worst_disj_obj = 0.;           ///< worst disjunctive bound in this round
  double root_obj = 0.;                 ///< root objective value of the disjunction
  int num_root_bounds_changed = 0;      ///< number of bounds changed at the root of the disjunction
  std::string exit_reason = "UNKNOWN";  ///< exit reason of the cut generator for this round
  double gen_time = 0.;                 ///< time that was spent generating the cuts in this round
  std::vector<std::pair<std::string, double>> stats; ///< other named per-round statistics (names must not contain whitespace)
  std::vector<std::string> cut_type;    ///< one entry per cut (e.g., "VPC")
  std::vector<std::string> obj_type;    ///< one entry per cut: objective used to generate the cut (e.g., "TIGHT_POINTS")
}; /* CutFileRoundInfo */

/// @brief Header information stored in a cut file
struct CutFileInfo {
  static constexpr int VERSION = 2;     ///< current file format version (version 1 files can still be read)
  int version = VERSION;                ///< format version of the file that was read (files are always written in #VERSION)
  std::string instance;                 ///< instance name (whitespace is replaced by '_' on write)
  int num_cols = 0;                     ///< number of columns of the problem the cuts were generated for
  double lp_obj = 0.;                   ///< LP relaxation value of the problem the cuts were generated for
  std::vector<CutFileRoundInfo> rounds; ///< one entry per round
}; /* CutFileInfo */

/**
 * @brief Write cuts from all rounds to \p filename
 * @details \p cuts_by_round must have the same size as \p info.rounds.
 *   If the cut_type / obj_type vector for a round does not have one entry per cut, "UNKNOWN" is written.
 * @return true on success; on failure, \p error_msg describes the problem
 */
bool writeCutsToFile(const std::string& filename, const CutFileInfo& info,
    const std::vector<OsiCuts>& cuts_by_round, std::string& error_msg);

/**
 * @brief Read cuts written by #writeCutsToFile
 * @details Clears and fills \p info and \p cuts_by_round (one OsiCuts per round).
 *   Checks the format version, that every column index is in [0, num_cols) and appears once per cut,
 *   that counts are in range, and that counts match.
 * @return true on success; on failure, \p error_msg describes the problem
 */
bool readCutsFromFile(const std::string& filename, CutFileInfo& info,
    std::vector<OsiCuts>& cuts_by_round, std::string& error_msg);
