/**
 * @file BBHelper.hpp
 * @author A. M. Kazachkov
 * @date 2018-11-19
 * @brief Helper functions for branch-and-bound
 */
#pragma once

#include <vector>
#include <string>
#include <cmath> // abs
#include <algorithm> // max

class PartialBBDisjunction;
class OsiSolverInterface;
class TimeStats;
class OsiCuts;

namespace VPCParametersNamespace {
  struct VPCParameters;
}

// Defined here
struct BBInfo;
struct SummaryBBInfo;

struct BBInfo {
  double obj = 0.; // objective value of best IP-feasible solution
  double bound = 0.; // best dual bound found (best objective of any leaf node)
  long iters = 0; // # iters to solve the instance
  long nodes = 0; // # nodes to solve the instance
  long root_passes = 0; // # passes of cuts at the root node
  double first_cut_pass = 0.; // bound after one round of cuts at the root
  double last_cut_pass = 0.; // bound after last round of cuts at the root
  long root_iters = 0; // # iters spent at root node
  double root_time = 0.; // time spent at the root node
  double last_sol_time = 0.; // time that best IP-feasible solution was found
  double time = 0.; // total time to solve the instance
  long num_cuts_not_added = 0; // # cuts not added as user cuts in the Gurobi user cut callback (addCut threw, or a non-finite coefficient or rhs); failed lazy copies are not counted
  double work = -1.; // Gurobi work units of the run (the Work attribute; deterministic for a given seed and thread count, unlike time); -1 if not available (another solver, or Gurobi before 9.5); written only in the WORK columns at the end of the row, not in BB_INFO_CONTENTS, so existing columns keep their places
  long cutoff_no_sol = 0; // 1 if the run had a cutoff from use_best_bound and ended with no feasible solution (the cutoff may be below the optimum; rerun without it); in the best and avg rows of a summary: max and sum over the runs
}; /* BBInfo */
enum BBInfoEnum {
  OBJ_BB_INFO_IND,
  BOUND_BB_INFO_IND,
  ITERS_BB_INFO_IND,
  NODES_BB_INFO_IND,
  ROOT_PASSES_BB_INFO_IND,
  FIRST_CUT_PASS_BB_INFO_IND,
  LAST_CUT_PASS_BB_INFO_IND,
  ROOT_ITERS_BB_INFO_IND,
  ROOT_TIME_BB_INFO_IND,
  LAST_SOL_TIME_BB_INFO_IND,
  TIME_BB_INFO_IND,
  NUM_CUTS_NOT_ADDED_BB_INFO_IND,
  CUTOFF_NO_SOL_BB_INFO_IND,
  NUM_BB_INFO
};
const std::vector<std::string> BB_INFO_CONTENTS = {
    "OBJ", "BOUND", "ITERS", "NODES", "ROOT_PASSES", "FIRST_CUT_PASS", "LAST_CUT_PASS", "ROOT_ITERS", "ROOT_TIME", "LAST_SOL_TIME", "TIME", "NUM_CUTS_NOT_ADDED", "CUTOFF_NO_SOL"
};

struct SummaryBBInfo {
  int num_cuts = 0;
  BBInfo first_bb_info, best_bb_info, avg_bb_info;
  std::vector<BBInfo> vec_bb_info;
};

/** @brief Perform branch-and-bound experiments */
void runBBTests(const VPCParametersNamespace::VPCParameters& base_params, SummaryBBInfo* const info_nocuts,
    SummaryBBInfo* const info_mycuts, SummaryBBInfo* const info_allcuts,
    const std::string fullfilename, const OsiSolverInterface* const solver,
    const double best_bound, const OsiCuts* vpcs, const OsiCuts* const gmics = NULL,
    std::vector<double>* const ip_solution = nullptr);

inline void initializeBBInfo(BBInfo& info, double obj = 0.) {
  info.obj = obj;
  info.bound = obj;
  info.iters = 0;
  info.nodes = 0;
  info.root_passes = 0;
  info.first_cut_pass = 0.;
  info.last_cut_pass = 0.;
  info.root_iters = 0;
  info.root_time = 0.;
  info.last_sol_time = 0.;
  info.time = 0.;
  info.num_cuts_not_added = 0;
  info.cutoff_no_sol = 0;
}

/**
 * @brief Tolerance t used with use_best_bound when the best known objective value is z:
 * the B&B solver gets a cutoff at z + t and a bound stop at z - t (minimization; mirrored for maximization),
 * with t = 1e-9 * max(1, |z|), so the margin scales with the objective (a fixed 1e-7 vanishes in a double above about 1e9)
 */
inline double bestBoundTolerance(const double best_bound) {
  return 1e-9 * std::max(1., std::abs(best_bound));
}

/**
 * @brief Prints a warning that a B&B run with a cutoff from use_best_bound ended with no feasible solution
 * (so the cutoff may be below the optimum, and the run should be repeated without it)
 */
void warnCutoffNoSolution(const char* const solver_name, const int status, const double cutoff);
void updateBestBBInfo(BBInfo& min_info, const BBInfo& curr_info, const bool first);
void averageBBInfo(BBInfo& avg_info, const std::vector<BBInfo>& info);

void createStringFromBBInfoVec(const std::vector<BBInfo>& vec_info,
    std::vector<std::string>& vec_str);

/**
 * Creates temporary file (in /tmp, or in TMPFOLDER if set) so that it can be read by a different solver
 * It does not delete the file
 */
void createTmpFileCopy(const VPCParametersNamespace::VPCParameters& params,
    const OsiSolverInterface* const solver, std::string& f_name);

