/**
 * @file main.cpp
 * @author A. M. Kazachkov
 * @date 2018-12-24
 */

// V-Polyhedral Disjunctive Cuts
// Author:   A. M. Kazachkov
// Date:     2018-Dec-24
//-----------------------------------------------------------------------------

#include <iostream>
#include <cstdio>
#include <string>
#include <vector>
#include <chrono> // for timing
#include <limits> // numeric_limits
#include <memory> // for smart pointers

// For option handling
#include <exception> // std::exception
#include <fstream> // std::ifstream, to check an existing log's header
#include <getopt.h> // getopt, getopt_long, no_argument = 0, required_argument = 1, optional_argument = 2
#include <sys/stat.h> // stat, to check --tmp_folder
#include <unistd.h> // access, to check --tmp_folder

// COIN-OR
#include <OsiCuts.hpp>
#include <CglGMI.hpp>

// Project files
#include "analysis.hpp" // analyzeStrength, analalyzeBB
#include "BBHelper.hpp" // runBBTests
#include "CutIO.hpp" // readCutsFromFile, writeCutsToFile
#include "CglVPC.hpp"
#include "CutHelper.hpp"
#include "Disjunction.hpp" // needed to access disjunction properties
#include "DisjunctionHelper.hpp" // for custom disjunctions
#include "preprocess.hpp" // performCleaning
#include "SolverHelper.hpp" // initializeSolver
#include "SolverInterface.hpp"
#include "VPCParameters.hpp"
using namespace VPCParametersNamespace;
#include "TimeStats.hpp"
#include "utility.hpp"
#include "VPCError.hpp" // VPCError

#ifdef CALC_COND_NUM
#include "condition_number.hpp" // compute_condition_number
#endif

#ifdef USE_GUROBI
#include "GurobiHelper.hpp" // for obtaining ip opt
#endif

#ifdef VPC_DEBUG
#include "debug.hpp"
#endif

enum OverallTimeStats {
  INIT_SOLVE_TIME,
  GOMORY_GEN_TIME,
  GOMORY_APPLY_TIME,
  CUT_TOTAL_TIME,
  VPC_GEN_TIME,
  VPC_APPLY_TIME,
  VPC_INIT_SOLVE_TIME,
  VPC_DISJ_SETUP_TIME,
  VPC_DISJ_GEN_TIME,
  VPC_PRLP_SETUP_TIME,
  VPC_PRLP_SOLVE_TIME,
  VPC_GEN_CUTS_TIME,
  BB_TIME,
  TOTAL_APPLY_TIME,
  TOTAL_TIME,
  NUM_TIME_STATS
}; /* OverallTimeStats */
const std::vector<std::string> OverallTimeStatsName {
  "INIT_SOLVE_TIME",
  "GOMORY_GEN_TIME",
  "GOMORY_APPLY_TIME",
  "CUT_TOTAL_TIME",
  "VPC_GEN_TIME",
  "VPC_APPLY_TIME",
  "VPC_INIT_SOLVE_TIME",
  "VPC_DISJ_SETUP_TIME",
  "VPC_DISJ_GEN_TIME",
  "VPC_PRLP_SETUP_TIME",
  "VPC_PRLP_SOLVE_TIME",
  "VPC_GEN_CUTS_TIME",
  "BB_TIME",
  "TOTAL_APPLY_TIME",
  "TOTAL_TIME"
}; /* OverallTimeStatsName */

// Main file variables
VPCParameters params;

OsiSolverInterface *solver;               ///< stores the cuts we actually want to "count" (i.e., the base LP from which we generate cuts in each round)
OsiSolverInterface *origSolver;           ///< original solver in case we wish to come back to it later
OsiSolverInterface* GMICSolver = NULL;    ///< only GMICs
OsiSolverInterface* VPCSolver = NULL;     ///< if GMICs count, this is only VPCs; otherwise, it is both GMICs and VPCs
OsiSolverInterface* allCutsSolver = NULL; ///< all generated cuts (same as solver if no GMICs, in which case not generated)

OsiCuts gmics, vpcs;
CutFileInfo loadedCutFileInfo;    ///< header and per-round information read with --load_cuts (see CutIO.hpp)
std::vector<OsiCuts> loadedCuts;   ///< cuts read with --load_cuts, one entry per round

std::string dir = "", filename_stub = "", instname = "", in_file_ext = "";

CglVPC::ExitReason exitReason;
TimeStats timer;
std::time_t start_time_t, end_time_t;
char start_time_string[25];

const int HOST_NAME_MAX = 1024;
char hostname[HOST_NAME_MAX];
// For CPU model and number
std::string cpu_model = "";
int cpu_id = -1;
bool log_has_work_columns = true; // false if appending to a log whose header predates the WORK columns (#154)
#ifdef __linux__
#include <sched.h> // for cpu_id
#endif

SummaryBoundInfo boundInfo;
std::vector<SummaryBoundInfo> boundInfoVec;
SummaryBBInfo info_nocuts, info_mycuts, info_allcuts;
SummaryDisjunctionInfo disjInfo;
std::vector<SummaryCutInfo> cutInfoVec, cutInfoGMICVec;
SummaryCutInfo cutInfo, cutInfoGMICs;

// For output
std::string cut_output = "", bb_output = "";

// #ifdef CODE_VERSION
// const std::string CODE_VERSION_STRING = x_macro_to_string(CODE_VERSION);
// #endif
#ifdef VPC_VERSION
const std::string VPC_VERSION_STRING = x_macro_to_string(VPC_VERSION);
#endif
#ifdef VPC_CBC_VERSION
const std::string CBC_VERSION_STRING = x_macro_to_string(VPC_CBC_VERSION);
#endif
#ifdef VPC_CLP_VERSION
const std::string CLP_VERSION_STRING = x_macro_to_string(VPC_CLP_VERSION);
#endif
#ifdef USE_GUROBI
#include <gurobi_c++.h>
const std::string GUROBI_VERSION_STRING = std::to_string(GRB_VERSION_MAJOR) + "." + std::to_string(GRB_VERSION_MINOR) + std::to_string(GRB_VERSION_TECHNICAL);
#endif // USE_GUROBI
#ifdef USE_CPLEX
#include "ilcplex/cpxconst.h"
const std::string CPLEX_VERSION_STRING = std::to_string(CPX_VERSION_VERSION) + "." + std::to_string(CPX_VERSION_RELEASE) + "." + std::to_string(CPX_VERSION_MODIFICATION);
#endif // USE_CPLEX

// Catch abort signal if it ever gets sent
/**
 * Catch a signal. You can output debugging info.
 * If you return from this function, and it was called
 * because abort() was called, your program will exit or crash anyway
 * (with a dialog box on Windows).
 */
#include <csignal>
void signal_handler_with_error_msg(int signal_number) {
  std::string time_name = OverallTimeStatsName[OverallTimeStats::TOTAL_TIME];
  const int time_id = timer.get_id(time_name);
  if (time_id >= 0) {
    const double elapsed_time = timer.get_total_time(time_id);
    error_msg(errorstring, "Abort or seg fault message received. Signal number: %d. Elapsed time: %1.2f.\n", signal_number, elapsed_time);
    writeErrorToLog(errorstring, params.logfile);
  } else {
    error_msg(errorstring, "Abort or seg fault message received. Signal number: %d.\n", signal_number);
    writeErrorToLog(errorstring, params.logfile);
  }
  exit(1);
} /* signal_handler_with_error_msg */

int startUp(int argc, char** argv);
int processArgs(int argc, char** argv);
void doCustomRoundOfCuts(int round_ind, OsiCuts& vpcs, CglVPC& gen, int& num_disj);
int wrapUp(int retCode, int argc, char** argv);
void saveEmptyCutFile();

int runVPC(int argc, char** argv);

/****************** MAIN FUNCTION **********************/
/**
 * Run VPC (#runVPC), and turn an error thrown by it into exit code 1, as exit(1) did.
 * A VPCError raised with fail(msg, true) has already been printed and logged where it was raised;
 * any other error is printed to stderr and written to the log here.
 */
int main(int argc, char** argv) {
  std::string uncaught_msg;
  try {
    return runVPC(argc, argv);
  } catch (const VPCError& e) {
    if (e.alreadyLogged()) {
      return 1;
    }
    uncaught_msg = e.what();
  } catch (const std::exception& e) {
    uncaught_msg = std::string("Exception: ") + e.what();
  }
  if (uncaught_msg.empty() || uncaught_msg.back() != '\n') {
    uncaught_msg += "\n";
  }
  error_msg(errorstring, "%s", uncaught_msg.c_str());
  writeErrorToLog(errorstring, params.logfile);
  return 1;
} /* main */

/// Body of main: set up, generate cuts, and run the experiments
int runVPC(int argc, char** argv) {
  // Do this early in your program's initialization
  std::signal(SIGABRT, signal_handler_with_error_msg);
  std::signal(SIGSEGV, signal_handler_with_error_msg);
  assert( OverallTimeStatsName.size() == OverallTimeStats::NUM_TIME_STATS );

  //====================================================================================================//
  // Set up timing
  for (int t = 0; t < OverallTimeStats::NUM_TIME_STATS; t++) {
    timer.register_name(OverallTimeStatsName[t]);
  }

  //====================================================================================================//
  // Print welcome message, set up logfile
  timer.start_timer(OverallTimeStats::TOTAL_TIME);
  int status = startUp(argc, argv);
  if (status) { return status; }

  //====================================================================================================//
  // Set up solver and get initial solution
  initializeSolver(solver, params.get(stringParam::FILENAME), params.get(VPCParametersNamespace::intParam::VERBOSITY), params.get(VPCParametersNamespace::doubleParam::TIMELIMIT), params.logfile, &params.file_obj_sense);
  // boundInfo.ip_obj is in the minimization sense vpc works in, like the other objective values in boundInfo,
  // so gap statistics are right for a maximization; the IP_OBJ parameter stays in the instance file's sense,
  // which the branch-and-bound solvers' cutoffs expect (#141)
  if (!isInfinity(std::abs(boundInfo.ip_obj))) {
    boundInfo.ip_obj *= params.file_obj_sense;
  }
  timer.start_timer(OverallTimeStats::INIT_SOLVE_TIME);
  solver->initialSolve();
  if (!checkSolverOptimality(solver, false)) {
    error_msg(errorstring, "Unable to solve initial LP relaxation.\n");
    writeErrorToLog(errorstring, params.logfile);
    exit(1);
  }
  timer.end_timer(OverallTimeStats::INIT_SOLVE_TIME);
  boundInfo.lp_obj = solver->getObjValue();

  //====================================================================================================//
  // Save original solver in case we wish to come back to it later
  origSolver = solver->clone();
  if (!origSolver->isProvenOptimal()) {
    origSolver->initialSolve();
    checkSolverOptimality(origSolver, false);
  }

  // Also save copies for calculating other objective values
  // We only need these if cuts other than VPCs are generated
  // The "solver" is the one used for generating cuts for each round
  // solver        ::  stores the cuts we actually want to "count"
  // GMICSolver    ::  only GMICs
  // VPCSolver     ::  if GMICs count, this is only VPCs; otherwise, it is both GMICs and VPCs
  // allCutsSolver ::  all generated cuts
  if (params.get(GOMORY) != 0) {
    GMICSolver = solver->clone();
    VPCSolver = solver->clone();
    allCutsSolver = solver->clone();
  }

  //====================================================================================================//
  // Information from each round of cuts will be saved and optionally printed
  int num_rounds = params.get(ROUNDS); // not const in case we do not exhaust the limit
#ifndef CALC_COND_NUM
  const bool COMPUTE_COND_NUM = false;
#else
  const bool COMPUTE_COND_NUM = false;
#endif
  std::vector<OsiCuts> vpcs_by_round(num_rounds);
  cutInfoVec.resize(num_rounds);
  cutInfoGMICVec.resize(num_rounds);
  boundInfoVec.resize(num_rounds);

  std::vector<double> gmic_gen_time_by_round(num_rounds);
  std::vector<double> gmic_apply_time_by_round(num_rounds);
  //std::vector<double> gmic_cond_num1_by_round(num_rounds);
  std::vector<double> gmic_cond_num2_by_round;
  std::vector<double> vpc_gen_time_by_round(num_rounds);
  std::vector<double> vpc_apply_time_by_round(num_rounds);

  //std::vector<double> vpc_cond_num1_by_round(num_rounds);
  std::vector<double> vpc_cond_num2_by_round;
  if (COMPUTE_COND_NUM) {
    gmic_cond_num2_by_round.resize(num_rounds);
    vpc_cond_num2_by_round.resize(num_rounds);
  }

  //====================================================================================================//
  { // Check whether the initial solution is integer-feasible
    const double intTol = params.get(doubleParam::AWAY);
    fprintf(stdout, "\n## Checking integrality of initial solution using tolerance %g. ##\n", intTol);

    // Now check using solver's getFractionalIndices
    std::vector<int> fracCore = solver->getFractionalIndices(intTol);
    if (static_cast<int>(fracCore.size()) == 0) {
      boundInfo.ip_obj = boundInfo.lp_obj;
      params.set(doubleParam::IP_OBJ, params.file_obj_sense * boundInfo.ip_obj); // in the file's sense (#141)
      warning_msg(warnstring, "solver->getFractionalIndices(%g): Initial solution with value %.6f is integer-feasible.\n", intTol, boundInfo.lp_obj);
    } else {
      // fprintf(stdout, "solver->getFractionalIndices(%g): Initial solution is not integer-feasible. %d fractional variables.\n", intTol, (int) fracCore.size());
    }

    // // Double check manually
    // std::vector<int> fracCore2;
    // for (int i = 0; i < solver->getNumCols(); i++) {
    //   if (solver->isInteger(i)) {
    //     if (!isZero(sol[i] - std::round(sol[i]), intTol)) {
    //       fracCore2.push_back(i);
    //     }
    //   }
    // }
    // if (static_cast<int>(fracCore2.size()) == 0) {
    //   boundInfo.ip_obj = boundInfo.lp_obj;
    //   params.set(doubleParam::IP_OBJ, boundInfo.ip_obj);
    //   warning_msg(warnstring, "Manual check: Initial solution is integer-feasible.\n");
    // } else {
    //   // fprintf(stdout, "Manual check: Initial solution is not integer-feasible. %d fractional variables.\n", (int) fracCore2.size());
    // }

    // If no integer variables are fractional, exit early
    if (static_cast<int>(fracCore.size()) == 0) {
      exitReason = CglVPC::ExitReason::OPTIMAL_SOLUTION_FOUND_EXIT;
      saveEmptyCutFile();
      return wrapUp(0, argc, argv);
    }
  } // Check whether the initial solution is integer-feasible

  /** DEBUG TESTING BARRIER METHOD {
    OsiClpSolverInterface* interiorSolver = dynamic_cast<OsiClpSolverInterface*>(solver->clone());
    interiorSolver->getModelPtr()->barrier(false);

    if (interiorSolver->isProvenOptimal()) {
      std::cout << "Original\tBarrier\n";
      for (int i = 0; i < solver->getNumCols(); i++) {
        std::cout << solver->getColSolution()[i] << "\t";
        std::cout << interiorSolver->getColSolution()[i] << "\n";
      }
    } else {
      std::cerr << "Barrier method does not result in optimal solution." << std::endl;
    }
    exit(1);
  } **/

  //====================================================================================================//
  // Get IP solution if requested
  timer.end_timer(OverallTimeStats::TOTAL_TIME);
  std::vector<double> ip_solution;
  if (params.get(TEMP) == static_cast<int>(TempOptions::CHECK_CUTS_AGAINST_BB_OPT)) {
    printf("\n## Try to find optimal IP solution to compare against. ##\n");
    BBInfo tmp_bb_info;
#ifdef USE_GUROBI
    int strategy = params.get(BB_STRATEGY);
    // If no solfile provided, check if we can find it in the same directory as the instance
    if (params.get(SOLFILE).empty()) {
      std::string f_name = dir + "/" + instname + "_gurobi.mst.gz";
      if (fexists(f_name.c_str())) {
        printf("No solution provided, but solution file found at %s.\n", f_name.c_str());
        params.set(SOLFILE, f_name);
      }
    }
    // If solfile provided, enable use_bound
    if (!params.get(SOLFILE).empty() && !use_bb_option(strategy, VPCParametersNamespace::BB_Strategy_Options::use_best_bound)) {
      strategy = enable_bb_option(strategy, VPCParametersNamespace::BB_Strategy_Options::use_best_bound);
    }
    doBranchAndBoundWithGurobi(params, strategy,
        params.get(stringParam::FILENAME).c_str(),
        tmp_bb_info, params.get(doubleParam::IP_OBJ), &ip_solution); // in the file's sense (#141)
#endif
#ifdef TRACE
    /*{/// DEBUG
    bool first = true;
    for (int i = 0; i < (int) ip_solution.size(); i++) {
      const double val = ip_solution[i];
      if (isZero(val)) continue;
      if (!first) printf(", ");
      else first = false;
      printf("(%d,%g)", i, val);
    }
    printf("\n");
    }*/ /// DEBUG
#endif
    if (ip_solution.size() > 0) {
      if (isInfinity(std::abs(boundInfo.ip_obj))) {
        const double ip_obj = dotProduct(ip_solution.data(), solver->getObjCoefficients(), solver->getNumCols()); // minimization sense
        boundInfo.ip_obj = ip_obj;
        params.set(doubleParam::IP_OBJ, params.file_obj_sense * ip_obj); // in the file's sense (#141)
        fprintf(stdout, "Best known IP objective value is %s.\n", stringValue(params.get(doubleParam::IP_OBJ), "%g").c_str());
      }
    }
  } // get IP opt
  timer.start_timer(OverallTimeStats::TOTAL_TIME);

  //====================================================================================================//
  // Possibly preprocess instead of doing cuts
  if (params.get(PREPROCESS) != 0) {
    // Cleaning involves running presolve and branching
    printf("\n## Starting preprocessing/cleaning of instance. ##\n");
    params.set(intParam::BB_MODE, 1); // only do no cuts branching
    performCleaning(params, solver, filename_stub, params.get(doubleParam::IP_OBJ), params.get(PREPROCESS)); // in the file's sense (#141)

    printf("\n## Finished preprocessing/cleaning of instance. ##\n");
    saveEmptyCutFile();
    return wrapUp(0, argc, argv);
  }

  //====================================================================================================//
  // Cuts can be read from a file instead of generated (--load_cuts), and generated cuts can be saved (--save_cuts)
  const bool LOAD_CUTS = !params.load_cuts_file.empty();
  const bool SAVE_CUTS = !params.save_cuts_file.empty();
  CutFileInfo savedCutFileInfo;
  savedCutFileInfo.instance = instname;
  savedCutFileInfo.num_cols = solver->getNumCols();
  savedCutFileInfo.lp_obj = solver->getObjValue();
  savedCutFileInfo.rounds.resize(num_rounds);
  if (LOAD_CUTS) {
    // The file was read in startUp (so that DISJ_TERMS from the file is printed with the parameters); check it matches this problem
    const std::string cutfile = params.load_cuts_file;
    if (loadedCutFileInfo.num_cols != solver->getNumCols()) {
      error_msg(errorstring, "Cut file %s was written for a problem with %d columns, but this problem has %d columns.\n",
          cutfile.c_str(), loadedCutFileInfo.num_cols, solver->getNumCols());
      writeErrorToLog(errorstring, params.logfile);
      exit(1);
    }
    const double lp_obj = solver->getObjValue();
    if (std::abs(loadedCutFileInfo.lp_obj - lp_obj) > 1e-6 * (1. + std::abs(lp_obj))) {
      warning_msg(warnstring, "Cut file %s was written for a problem with LP value %.10g (instance %s), but this problem has LP value %.10g.\n",
          cutfile.c_str(), loadedCutFileInfo.lp_obj, loadedCutFileInfo.instance.c_str(), lp_obj);
    }
    if ((int) loadedCutFileInfo.rounds.size() < num_rounds) {
      warning_msg(warnstring, "Cut file %s has %d round(s) of cuts but %d were requested; later rounds will have no VPCs.\n",
          cutfile.c_str(), (int) loadedCutFileInfo.rounds.size(), num_rounds);
    }
    printf("\n## Loaded %d round(s) of cuts from %s; VPCs will not be generated. ##\n",
        (int) loadedCutFileInfo.rounds.size(), cutfile.c_str());
  } // load cuts from file

  //====================================================================================================//
  // Process disjunction options, if different by round
  // Parse string DISJ_OPTIONS into vector of ints, splitting by default delimiter
  std::vector<int> disjOptions;
  if (parseDisjOptions(disjOptions, params)) {
    return wrapUp(1, argc, argv);
  }

  //====================================================================================================//
  // If requested, open cutrounds_logfile file then print header and round "0" information
  FILE* cutrounds_logfile = NULL;
  const int NUM_CUTROUND_INFO = 1 + 3 + 2*6 + 2*COMPUTE_COND_NUM; // round + 3 x bound + 2 x (num cuts, 3xdensity, gen time, apply time) + 2 x cond_num2 when computed
  if (use_temp_option(params.get(intParam::TEMP), TempOptions::PRINT_BOUND_BY_ROUND)) {
    std::string fileWithCuts = "cutrounds";
    const std::string logname = params.get(stringParam::LOGFILE);
    if (!logname.empty()) {
      std::string log_dir, log_instname, log_in_file_ext;
      parseFilename(log_dir, log_instname, log_in_file_ext, logname, params.logfile);
      fileWithCuts = log_dir + "/" + fileWithCuts + "_" + instname;
    }
    fileWithCuts += "_d" + stringValue(params.get(intParam::DISJ_TERMS), "%d");
    fileWithCuts += ".csv";
    cutrounds_logfile = fopen(fileWithCuts.c_str(), "w");
    if (!cutrounds_logfile) {
      error_msg(errorstring, "Unable to open file: %s.\n", fileWithCuts.c_str());
      writeErrorToLog(errorstring, params.logfile);
      exit(1);
    }
    printf("\n## Round-by-round information will be saved to file: %s. ##\n", fileWithCuts.c_str());

    int count = 0;
    fprintf(cutrounds_logfile, "%s,", instname.c_str()); count++;
    fprintf(cutrounds_logfile, "bound_gmic,"); count++;
    fprintf(cutrounds_logfile, "bound_vpc,"); count++;
    fprintf(cutrounds_logfile, "bound_all_cuts,"); count++;
    fprintf(cutrounds_logfile, "num_gmic,"); count++;
    fprintf(cutrounds_logfile, "min_density_gmic,"); count++;
    fprintf(cutrounds_logfile, "max_density_gmic,"); count++;
    fprintf(cutrounds_logfile, "avg_density_gmic,"); count++;
    fprintf(cutrounds_logfile, "gmic_gen_time,"); count++;
    fprintf(cutrounds_logfile, "gmic_apply_time,"); count++;
    //fprintf(cutrounds_logfile, "gmic_cond_num1,"); count++;
    if (COMPUTE_COND_NUM) { fprintf(cutrounds_logfile, "gmic_cond_num2,"); count++; }
    fprintf(cutrounds_logfile, "num_vpc,"); count++;
    fprintf(cutrounds_logfile, "min_density_vpc,"); count++;
    fprintf(cutrounds_logfile, "max_density_vpc,"); count++;
    fprintf(cutrounds_logfile, "avg_density_vpc,"); count++;
    fprintf(cutrounds_logfile, "vpc_gen_time,"); count++;
    fprintf(cutrounds_logfile, "vpc_apply_time,"); count++;
    //fprintf(cutrounds_logfile, "vpc_cond_num1,"); count++;
    if (COMPUTE_COND_NUM) { fprintf(cutrounds_logfile, "vpc_cond_num2,"); count++; }
    fprintf(cutrounds_logfile, "\n");
    assert(count == NUM_CUTROUND_INFO);

    //const double init_cond_num1 = compute_condition_number(solver,1);
#ifdef CALC_COND_NUM
    const double init_cond_num2 = COMPUTE_COND_NUM ? compute_condition_number(solver,2) : 0.0;
#endif

    count = 0;
    const double initSolveTime = timer.get_total_time(OverallTimeStats::INIT_SOLVE_TIME);
    fprintf(cutrounds_logfile, "%d,", 0); count++;
    fprintf(cutrounds_logfile, "%s,", stringValue(boundInfo.lp_obj,"%.20f").c_str()); count++;
    fprintf(cutrounds_logfile, "%s,", stringValue(boundInfo.lp_obj,"%.20f").c_str()); count++;
    fprintf(cutrounds_logfile, "%s,", stringValue(boundInfo.lp_obj,"%.20f").c_str()); count++;
    fprintf(cutrounds_logfile, "%d,", 0); count++;
    fprintf(cutrounds_logfile, "%f,", 0.); count++; // min density
    fprintf(cutrounds_logfile, "%f,", 0.); count++; // max density
    fprintf(cutrounds_logfile, "%f,", 0.); count++; // avg density
    fprintf(cutrounds_logfile, "%f,", 0.); count++;
    fprintf(cutrounds_logfile, "%f,", initSolveTime); count++;
    //fprintf(cutrounds_logfile, "%s,", stringValue(init_cond_num1, "%.20f").c_str()); count++;
#ifdef CALC_COND_NUM
    if (COMPUTE_COND_NUM) { fprintf(cutrounds_logfile, "%s,", stringValue(init_cond_num2, "%.20f").c_str()); count++; }
#endif
    fprintf(cutrounds_logfile, "%d,", 0); count++;
    fprintf(cutrounds_logfile, "%f,", 0.); count++; // min density
    fprintf(cutrounds_logfile, "%f,", 0.); count++; // max density
    fprintf(cutrounds_logfile, "%f,", 0.); count++; // avg density
    fprintf(cutrounds_logfile, "%f,", 0.); count++;
    fprintf(cutrounds_logfile, "%f,", initSolveTime); count++;
#ifdef CALC_COND_NUM
    //fprintf(cutrounds_logfile, "%s,", stringValue(init_cond_num1, "%.20f").c_str()); count++;
    if (COMPUTE_COND_NUM) { fprintf(cutrounds_logfile, "%s,", stringValue(init_cond_num2, "%.20f").c_str()); count++; }
#endif
    fprintf(cutrounds_logfile, "\n");
    assert(count == NUM_CUTROUND_INFO);
  } // print header to cutrounds_logfile file


  //====================================================================================================//
  // Now do rounds of cuts, until a limit is reached (e.g., time, number failures, number cuts, or all rounds are exhausted)
  boundInfo.num_vpc = 0, boundInfo.num_gmic = 0;
  int round_ind = 0;
  for (round_ind = 0; round_ind < num_rounds; ++round_ind) {
    if (num_rounds > 1) {
      printf("\n## Starting round %d/%d. ##\n", round_ind+1, num_rounds);
    }
    int num_disj = 0;

    // Initialize all the boundInfo entries for this round
    boundInfoVec[round_ind].lp_obj = solver->getObjValue();
    boundInfoVec[round_ind].num_vpc = 0;
    boundInfoVec[round_ind].num_gmic = 0;

    timer.start_timer(OverallTimeStats::CUT_TOTAL_TIME);

    //====================================================================================================//
    // Generate Gomory cuts
    // > 0: apply cuts to solver (affects disjunctive cuts generated);
    // < 0: apply cuts to strCutSolver only
    // Option 1: GglGMI
    // (to be added) Option 2: custom generate intersection cuts, calculate Farkas certificate, do strengthening
    // (to be added) Option 3: custom generate intersection cuts, calculate Farkas certificate, do closed-form strengthening
    OsiCuts currGMICs;
    if (params.get(GOMORY) == -1 || params.get(GOMORY) == 1) {
      // Generate GMICs
      const double gmic_gen_start_time = timer.get_total_time(OverallTimeStats::GOMORY_GEN_TIME);
      timer.start_timer(OverallTimeStats::GOMORY_GEN_TIME);

      CglGMI GMIGen;
      // Set parameters so that many GMIs are generated
      // CglGMI's MAX_SUPPORT parameter is equivalent to the MIN_SUPPORT_THRESHOLD value in this code
      // CglGMI's sparsity parameter rejects with bad support when # cut coefficient nonzeros >= MAX_SUPPORT + MAX_SUPPORT_REL * # cols
      // This means that there will be a constant offset on the max allowable support for GMICs compared to VPCs (in the favor of GMICs being denser)
      GMIGen.getParam().setMAX_SUPPORT(params.get(intConst::MIN_SUPPORT_THRESHOLD));
      GMIGen.getParam().setMAX_SUPPORT_REL(params.get(doubleParam::MAX_SUPPORT_REL));
      //GMIGen.getParam().setMAXDYN(params.get(doubleConst::MAX_DYN));
      GMIGen.getParam().setMAXDYN(solver->getInfinity());
      GMIGen.getParam().setMINVIOL(0.0);
      GMIGen.generateCuts(*solver, currGMICs);

      timer.end_timer(OverallTimeStats::GOMORY_GEN_TIME);
      const double gmic_gen_end_time = timer.get_total_time(OverallTimeStats::GOMORY_GEN_TIME);
      gmic_gen_time_by_round[round_ind] = gmic_gen_end_time - gmic_gen_start_time;

      // Apply GMICs to solvers
      boundInfo.num_gmic += currGMICs.sizeCuts();
      boundInfoVec[round_ind].num_gmic += currGMICs.sizeCuts();
      gmics.insert(currGMICs);

      // For timing, only count first application, to solver with only GMICs,
      // to get a sense of how a single LP relaxation is affected
      timer.start_timer(OverallTimeStats::GOMORY_APPLY_TIME);
      const double gmic_apply_start_time = timer.get_total_time(OverallTimeStats::GOMORY_APPLY_TIME);
      applyCutsCustom(GMICSolver, currGMICs, params.logfile);
      const double gmic_apply_end_time = timer.get_total_time(OverallTimeStats::GOMORY_APPLY_TIME);
      timer.end_timer(OverallTimeStats::GOMORY_APPLY_TIME);
      gmic_apply_time_by_round[round_ind] = gmic_apply_end_time - gmic_apply_start_time;

      // Update bound
      boundInfo.gmic_obj = GMICSolver->getObjValue();
      boundInfoVec[round_ind].gmic_obj = boundInfo.gmic_obj;

      // Update condition numbers
#ifdef CALC_COND_NUM
      //gmic_cond_num1_by_round[round_ind] = compute_condition_number(GMICSolver, 1);
      if (COMPUTE_COND_NUM) {
        gmic_cond_num2_by_round[round_ind] = compute_condition_number(GMICSolver, 2);
      }
#endif

      if (params.get(GOMORY) > 0) {
        applyCutsCustom(solver, currGMICs, params.logfile);
      }
      applyCutsCustom(allCutsSolver, currGMICs, params.logfile);

      updateGMICInfo(cutInfoGMICVec[round_ind], &currGMICs, params.get(EPS) / 2.);
    } // Gomory cut generation

    //====================================================================================================//
    // Now for more general cuts
    if ((params.get(VPCParametersNamespace::intParam::MODE) != static_cast<int>(VPCParametersNamespace::VPCMode::DISJ_SET_PBB))
        && ((int) disjOptions.size() > round_ind)) {
      params.set(intParam::DISJ_TERMS, disjOptions[round_ind]);
    }
    const bool LOAD_THIS_ROUND = LOAD_CUTS && round_ind < (int) loadedCutFileInfo.rounds.size();
    if (LOAD_THIS_ROUND) {
      params.set(intParam::DISJ_TERMS, loadedCutFileInfo.rounds[round_ind].num_disj_terms);
    }
    // A loaded round is a VPC round exactly when it was one in the run that saved it (#79);
    // a version 1 file does not record this, so its rule is the one the code had then
    const bool SHOULD_GENERATE_VPCS = LOAD_THIS_ROUND
        ? (loadedCutFileInfo.rounds[round_ind].vpc_round
            || (loadedCutFileInfo.version < 2 && disjOptions.size() > 0))
        : (params.get(intParam::DISJ_TERMS) != 0 || disjOptions.size() > 0);
    const bool USE_CUSTOM = (params.get(intParam::MODE) == static_cast<int>(VPCParametersNamespace::VPCMode::CUSTOM));

    CutFileRoundInfo& savedRoundInfo = savedCutFileInfo.rounds[round_ind];
    if (LOAD_THIS_ROUND) {
      savedRoundInfo = loadedCutFileInfo.rounds[round_ind]; // so that --save_cuts with --load_cuts copies the file
      // A copy is written in version 2, so record what this run did with the round
      // (for a version 1 file, --disj_options can make a round without terms or cuts a VPC round)
      savedRoundInfo.vpc_round = SHOULD_GENERATE_VPCS;

      // Restore the exit reason of every loaded round, as the saving run had it (#79);
      // a version 1 file did not record it for a GMIC-only round, so such a round keeps the previous one
      if (SHOULD_GENERATE_VPCS || loadedCutFileInfo.version >= 2) {
        exitReason = CglVPC::ExitReason::UNKNOWN;
        for (int i = 0; i < static_cast<int>(CglVPC::ExitReason::NUM_EXIT_REASONS); i++) {
          if (CglVPC::ExitReasonName[i] == savedRoundInfo.exit_reason) {
            exitReason = static_cast<CglVPC::ExitReason>(i);
            break;
          }
        }
      } else {
        // Record the exit reason this round keeps, so the version 2 copy repeats it
        savedRoundInfo.exit_reason = CglVPC::ExitReasonName[static_cast<int>(exitReason)];
      }
    }
    if (LOAD_CUTS && SHOULD_GENERATE_VPCS) {
      // Use cuts from file instead of generating them; VPC_GEN_TIME is the time to copy them in
      const double vpc_start_time = timer.get_total_time(OverallTimeStats::VPC_GEN_TIME);
      timer.start_timer(OverallTimeStats::VPC_GEN_TIME);
      if (LOAD_THIS_ROUND) {
        const CutFileRoundInfo& loadedRoundInfo = loadedCutFileInfo.rounds[round_ind];
        vpcs_by_round[round_ind] = loadedCuts[round_ind];
        const int num_loaded = vpcs_by_round[round_ind].sizeCuts();
        boundInfo.num_vpc += num_loaded;
        boundInfoVec[round_ind].num_vpc += num_loaded;
        num_disj = loadedRoundInfo.num_disj;
        if (num_disj > 0) {
          if (boundInfo.best_disj_obj < loadedRoundInfo.best_disj_obj) {
            boundInfo.best_disj_obj = loadedRoundInfo.best_disj_obj;
          }
          if (boundInfoVec[round_ind].best_disj_obj < loadedRoundInfo.best_disj_obj) {
            boundInfoVec[round_ind].best_disj_obj = loadedRoundInfo.best_disj_obj;
          }
          if (boundInfo.worst_disj_obj < loadedRoundInfo.worst_disj_obj) {
            boundInfo.worst_disj_obj = loadedRoundInfo.worst_disj_obj;
          }
          if (boundInfoVec[round_ind].worst_disj_obj < loadedRoundInfo.worst_disj_obj) {
            boundInfoVec[round_ind].worst_disj_obj = loadedRoundInfo.worst_disj_obj;
          }
          if (round_ind == 0) {
            boundInfo.num_root_bounds_changed = loadedRoundInfo.num_root_bounds_changed;
            boundInfo.root_obj = loadedRoundInfo.root_obj;
          }
          boundInfoVec[round_ind].num_root_bounds_changed = loadedRoundInfo.num_root_bounds_changed;
          boundInfoVec[round_ind].root_obj = loadedRoundInfo.root_obj;
        }
        // exitReason was restored above
        updateCutInfoFromLoadedCuts(cutInfoVec[round_ind], &vpcs_by_round[round_ind],
            loadedRoundInfo.cut_type, loadedRoundInfo.obj_type, params.get(EPS) / 2.);
        restoreRoundStats(loadedRoundInfo.stats, disjInfo, cutInfoVec[round_ind]);
        printf("\n## Round %d: loaded %d VPCs (originally generated in %.2f s; VPC_GEN_TIME reports only the time to load). ##\n",
            round_ind + 1, num_loaded, loadedRoundInfo.gen_time);
      } else {
        // Round beyond those in the file: no VPCs (and no exit reason from the generator)
        exitReason = CglVPC::ExitReason::UNKNOWN;
        setCutInfo(cutInfoVec[round_ind], 0, NULL);
        // With --save_cuts, record it as the VPC round with no cuts that it was (#79)
        savedRoundInfo.num_disj_terms = params.get(intParam::DISJ_TERMS);
        savedRoundInfo.vpc_round = true;
        savedRoundInfo.exit_reason = CglVPC::ExitReasonName[static_cast<int>(exitReason)];
      }
      timer.end_timer(OverallTimeStats::VPC_GEN_TIME);
      const double vpc_end_time = timer.get_total_time(OverallTimeStats::VPC_GEN_TIME);
      vpc_gen_time_by_round[round_ind] = vpc_end_time - vpc_start_time;
    } // check if LOAD_CUTS
    else if (SHOULD_GENERATE_VPCS) {
      const double vpc_start_time = timer.get_total_time(OverallTimeStats::VPC_GEN_TIME);
      timer.start_timer(OverallTimeStats::VPC_GEN_TIME);

      CglVPC gen(params, round_ind);

      // Store the initial solve time in order to set a baseline for the PRLP resolve time
      gen.timer.add_value(
          CglVPC::VPCTimeStatsName[static_cast<int>(CglVPC::VPCTimeStats::INIT_SOLVE_TIME)],
          timer.get_value(OverallTimeStats::INIT_SOLVE_TIME));

      // Proceed with custom disjunctions if specified; otherwise, the disjunction will be set up in the CglVPC class
      if (USE_CUSTOM) {
        doCustomRoundOfCuts(round_ind, vpcs_by_round[round_ind], gen, num_disj);
      } else {
        // Generate disjunctive cuts
        gen.generateCuts(*solver, vpcs_by_round[round_ind]); // solution may change slightly due to enable factorization called in getProblemData...

        // Update statistics about the disjunction objective value and cuts
        exitReason = gen.exitReason;
        if (gen.disj() || gen.disjSet()) {
          DisjunctionSet* disjSet = gen.disjSet();
          if (gen.disjSet() == NULL) {
            disjSet = new DisjunctionSet;
            disjSet->addDisjunction(gen.disj());
          }

          boundInfo.num_vpc += gen.num_cuts; // TODO: does this need to be in this "if", and do we need to subtract initial num cuts?
          boundInfoVec[round_ind].num_vpc += gen.num_cuts;

          for (const Disjunction* const disj : disjSet->disjunctions) {
            num_disj++;

            if (boundInfo.best_disj_obj < disj->best_obj) {
              boundInfo.best_disj_obj = disj->best_obj;
            }
            if (boundInfoVec[round_ind].best_disj_obj < disj->best_obj) {
              boundInfoVec[round_ind].best_disj_obj = disj->best_obj;
            }
            if (boundInfo.worst_disj_obj < disj->worst_obj) {
              boundInfo.worst_disj_obj = disj->worst_obj;
            }
            if (boundInfoVec[round_ind].worst_disj_obj < disj->worst_obj) {
              boundInfoVec[round_ind].worst_disj_obj = disj->worst_obj;
            }

            if (round_ind == 0) {
              // The following should be the same across all disjunctions
              boundInfo.num_root_bounds_changed = disj->common_changed_var.size();
              boundInfo.root_obj = disj->root_obj;
            }
            boundInfoVec[round_ind].num_root_bounds_changed = disj->common_changed_var.size();
            boundInfoVec[round_ind].root_obj = disj->root_obj;
          } // loop over disjunctions used for this round

          if (gen.disjSet() == NULL) {
            delete disjSet;
            disjSet = NULL;
          }
        } // check if any disjunctions were used
        updateDisjInfo(disjInfo, num_disj, gen);
        updateCutInfo(cutInfoVec[round_ind], gen, &vpcs_by_round[round_ind], params.get(EPS) / 2.);
      } // check if mode is _not_ CUSTOM

      // Update timing from underlying generator
      const TimeStats& vpctimer = gen.timer;
      std::vector<CglVPC::VPCTimeStats> vpc_stats = {
        CglVPC::VPCTimeStats::INIT_SOLVE_TIME,
        CglVPC::VPCTimeStats::DISJ_SETUP_TIME,
        CglVPC::VPCTimeStats::DISJ_GEN_TIME,
        CglVPC::VPCTimeStats::PRLP_SETUP_TIME,
        CglVPC::VPCTimeStats::PRLP_SOLVE_TIME,
        CglVPC::VPCTimeStats::GEN_CUTS_TIME,
      };
      std::vector<OverallTimeStats> overall_stats = {
        OverallTimeStats::VPC_INIT_SOLVE_TIME,
        OverallTimeStats::VPC_DISJ_SETUP_TIME,
        OverallTimeStats::VPC_DISJ_GEN_TIME,
        OverallTimeStats::VPC_PRLP_SETUP_TIME,
        OverallTimeStats::VPC_PRLP_SOLVE_TIME,
        OverallTimeStats::VPC_GEN_CUTS_TIME
      };
      for (int i = 0; i < (int) vpc_stats.size(); i++) {
        const CglVPC::VPCTimeStats stat = vpc_stats[i];
        const OverallTimeStats overall_stat = overall_stats[i];
        const clock_t currtimevalue = vpctimer.get_value(CglVPC::VPCTimeStatsName[static_cast<int>(stat)]);
        timer.add_value(overall_stat, currtimevalue);
      }

      timer.end_timer(OverallTimeStats::VPC_GEN_TIME);
      const double vpc_end_time = timer.get_total_time(OverallTimeStats::VPC_GEN_TIME);
      vpc_gen_time_by_round[round_ind] = vpc_end_time - vpc_start_time;

      // Record information needed to save these cuts to a file (--save_cuts)
      if (SAVE_CUTS) {
        savedRoundInfo.num_disj_terms = params.get(intParam::DISJ_TERMS);
        savedRoundInfo.vpc_round = true;
        savedRoundInfo.num_disj = num_disj;
        savedRoundInfo.best_disj_obj = boundInfoVec[round_ind].best_disj_obj;
        savedRoundInfo.worst_disj_obj = boundInfoVec[round_ind].worst_disj_obj;
        savedRoundInfo.root_obj = boundInfoVec[round_ind].root_obj;
        savedRoundInfo.num_root_bounds_changed = boundInfoVec[round_ind].num_root_bounds_changed;
        savedRoundInfo.exit_reason = CglVPC::ExitReasonName[static_cast<int>(exitReason)];
        savedRoundInfo.gen_time = vpc_gen_time_by_round[round_ind];
        savedRoundInfo.stats = collectRoundStats(disjInfo, gen);
        savedRoundInfo.cut_type.clear();
        savedRoundInfo.obj_type.clear();
        // gen is constructed for this round only, so its cutType/objType have one entry per cut in vpcs_by_round[round_ind]
        for (const CglVPC::CutType type : gen.cutType) {
          savedRoundInfo.cut_type.push_back(CglVPC::CutTypeName[static_cast<int>(type)]);
        }
        for (const CglVPC::ObjectiveType type : gen.objType) {
          savedRoundInfo.obj_type.push_back(CglVPC::ObjectiveTypeName[static_cast<int>(type)]);
        }
      }
    } // check if SHOULD_GENERATE_VPCS (num disj terms requested != 0)
    else { // else update cutInfo with blanks
      setCutInfo(cutInfoVec[round_ind], 0, NULL);
      if (!LOAD_THIS_ROUND) {
        // GMIC-only round: record it as one, with the exit reason it keeps, so loading repeats it (#79)
        savedRoundInfo.num_disj_terms = params.get(intParam::DISJ_TERMS);
        savedRoundInfo.vpc_round = false;
        savedRoundInfo.exit_reason = CglVPC::ExitReasonName[static_cast<int>(exitReason)];
      }
    }

    //====================================================================================================//
    // Check cuts against IP solution
    if (params.get(TEMP) == static_cast<int>(TempOptions::CHECK_CUTS_AGAINST_BB_OPT) && !ip_solution.empty()) {
      const int num_violated = checkCutsAgainstFeasibleSolution(vpcs_by_round[round_ind], ip_solution);
      printf("\n## Number of cuts violating the IP solution: %d ##\n", num_violated);
    }

    // Insert cuts generated in this round into set of all cuts
    vpcs.insert(vpcs_by_round[round_ind]);

    timer.end_timer(OverallTimeStats::CUT_TOTAL_TIME);
    
    //====================================================================================================//
    // Apply cuts
    printf("\n## Applying disjunctive cuts (# cuts = %d). ##\n", (int) vpcs_by_round[round_ind].sizeCuts());
    timer.start_timer(OverallTimeStats::TOTAL_APPLY_TIME);

    // To track time to apply VPCs, need to be careful of which solver they are being added to
    // If GOMORY = 0, then no GMICs generated; solver is only one that exists
    //   (VPCSolver and allCutsSolver are *not* created; but if they were, it would hold that solver = VPCSolver = allCutsSolver)
    // If GOMORY = 1, then solver has GMICs from this round applied already (will be identical to allCutsSolver)
    // If GOMORY = -1, then solver has only VPCs from prior rounds (will be identical to VPCSolver)
    // Recall that "solver" is the one used for generating cuts for each round
    if (vpcs_by_round[round_ind].sizeCuts() > 0) {
      if (params.get(GOMORY) != 0) { // GMICs generated, so need to track VPC-only objective with VPCSolver
        // Apply to "VPCSolver", which tracks effect of VPCs without other cuts
        const double vpc_apply_start_time = timer.get_total_time(OverallTimeStats::VPC_APPLY_TIME);
        timer.start_timer(OverallTimeStats::VPC_APPLY_TIME);
        applyCutsCustom(VPCSolver, vpcs_by_round[round_ind], params.logfile);
        timer.end_timer(OverallTimeStats::VPC_APPLY_TIME);
        const double vpc_apply_end_time = timer.get_total_time(OverallTimeStats::VPC_APPLY_TIME);
        vpc_apply_time_by_round[round_ind] = vpc_apply_end_time - vpc_apply_start_time;

        // Apply to "solver" which has either only VPCs or also GMICs depending on GOMORY parameter
        // When GOMORY = -1, VPCSolver and solver are identical
        applyCutsCustom(solver, vpcs_by_round[round_ind], params.logfile);

        // Apply to "allCutsSolver", which has all cuts
        // When GOMORY = 1, allCutsSolver and solver are identical
        applyCutsCustom(allCutsSolver, vpcs_by_round[round_ind], params.logfile);
      } // check if GMICs generated (params.get(GOMORY) != 0)
      else {
        // Else, no GMICs generated; only solver needed
        const double vpc_apply_start_time = timer.get_total_time(OverallTimeStats::VPC_APPLY_TIME);
        timer.start_timer(OverallTimeStats::VPC_APPLY_TIME);
        applyCutsCustom(solver, vpcs_by_round[round_ind], params.logfile);
        timer.end_timer(OverallTimeStats::VPC_APPLY_TIME);
        const double vpc_apply_end_time = timer.get_total_time(OverallTimeStats::VPC_APPLY_TIME);
        vpc_apply_time_by_round[round_ind] = vpc_apply_end_time - vpc_apply_start_time;
      }
    } // apply VPCs if any were generated
    timer.end_timer(OverallTimeStats::TOTAL_APPLY_TIME);

    // Update bound info
    boundInfo.vpc_obj      = (params.get(GOMORY) != 0) ? VPCSolver->getObjValue() : solver->getObjValue();
    boundInfo.gmic_vpc_obj = (params.get(GOMORY) != 0) ? allCutsSolver->getObjValue() : solver->getObjValue();
    boundInfo.all_cuts_obj = boundInfo.gmic_vpc_obj;

    // Also update the bound info for this round
    boundInfoVec[round_ind].gmic_vpc_obj = boundInfo.gmic_vpc_obj;
    boundInfoVec[round_ind].vpc_obj      = boundInfo.vpc_obj;
    boundInfoVec[round_ind].all_cuts_obj = boundInfo.all_cuts_obj;

    // Update condition number for VPCs
#ifdef CALC_COND_NUM
    //vpc_cond_num1_by_round[round_ind] = compute_condition_number((params.get(GOMORY) != 0) ? VPCSolver : solver, 1);
    if (COMPUTE_COND_NUM) {
      vpc_cond_num2_by_round[round_ind] = compute_condition_number((params.get(GOMORY) != 0) ? VPCSolver : solver, 2);
    }
#endif

    printf("\n*** INFO:\n");
    printf(
        "Round %d/%d: Completed round of VPC generation (exit reason: %s).\n", 
        round_ind + 1, params.get(ROUNDS),
        CglVPC::ExitReasonName[static_cast<int>(exitReason)].c_str());
    printf(
        "VPCs generated = %d. GMICs generated = %d.\n",
        vpcs_by_round[round_ind].sizeCuts(),
        boundInfoVec[round_ind].num_gmic);
    printf("Obj value: %s.\n",
        stringValue(solver->getObjValue(), "%1.6f").c_str());
    printf("Initial obj value: %s.\n",
        stringValue(boundInfo.lp_obj, "%1.6f").c_str());
    if (round_ind > 0) {
      printf("Round start obj value: %s.\n",
          stringValue(boundInfoVec[round_ind-1].all_cuts_obj, "%1.6f").c_str());
    }
    printf("Disj lb: %s.\n",
        stringValue(boundInfo.best_disj_obj, "%1.6f").c_str());
    printf("Elapsed time: %1.2f seconds. Time limit = %1.2f seconds.\n",
        timer.get_total_time(OverallTimeStatsName[OverallTimeStats::TOTAL_TIME]),
        params.get(TIMELIMIT));
    printf("***\n");
    fflush(stdout);

    // Print information from this round of cuts
    if (use_temp_option(params.get(intParam::TEMP), TempOptions::PRINT_BOUND_BY_ROUND)) {
      int count = 0;
      fprintf(cutrounds_logfile, "%d,", round_ind+1); count++;
      fprintf(cutrounds_logfile, "%s,", stringValue(boundInfoVec[round_ind].gmic_obj,"%.20f").c_str()); count++;
      fprintf(cutrounds_logfile, "%s,", stringValue(boundInfoVec[round_ind].vpc_obj,"%.20f").c_str()); count++;
      fprintf(cutrounds_logfile, "%s,", stringValue(boundInfoVec[round_ind].all_cuts_obj,"%.20f").c_str()); count++;
      fprintf(cutrounds_logfile, "%d,", boundInfoVec[round_ind].num_gmic); count++;
      fprintf(cutrounds_logfile, "%s,", 
        stringValue(
          (boundInfoVec[round_ind].num_gmic > 0)
            ? 100. * cutInfoGMICVec[round_ind].min_support / solver->getNumCols()
            : 0.,
          "%.6f",
          1e100
        ).c_str()
      ); count++;
      fprintf(cutrounds_logfile, "%s,", 
        stringValue(
          (boundInfoVec[round_ind].num_gmic > 0)
            ? 100. * cutInfoGMICVec[round_ind].max_support / solver->getNumCols()
            : 0.,
          "%.6f",
          1e100
        ).c_str()
      ); count++;
      fprintf(cutrounds_logfile, "%s,", 
        stringValue(
          (boundInfoVec[round_ind].num_gmic > 0)
            ? 100. * cutInfoGMICVec[round_ind].avg_support / solver->getNumCols()
            : 0.,
          "%.6f",
          1e100
        ).c_str()
      ); count++;
      fprintf(cutrounds_logfile, "%.20f,", gmic_gen_time_by_round[round_ind]); count++;
      fprintf(cutrounds_logfile, "%.20f,", gmic_apply_time_by_round[round_ind]); count++;
#ifdef CALC_COND_NUM
      //fprintf(cutrounds_logfile, "%s,", stringValue(gmic_cond_num1_by_round[round_ind], "%.20f").c_str()); count++;
      if (COMPUTE_COND_NUM) { fprintf(cutrounds_logfile, "%s,", stringValue(gmic_cond_num2_by_round[round_ind], "%.20f").c_str()); count++; }
#endif
      fprintf(cutrounds_logfile, "%d,", boundInfoVec[round_ind].num_vpc); count++;
      fprintf(cutrounds_logfile, "%s,", 
        stringValue(
          (boundInfoVec[round_ind].num_vpc > 0)
            ? 100. * cutInfoVec[round_ind].min_support / solver->getNumCols()
            : 0.,
          "%.6f",
          1e100
        ).c_str()
      ); count++;
      fprintf(cutrounds_logfile, "%s,", 
        stringValue(
          (boundInfoVec[round_ind].num_vpc > 0)
            ? 100. * cutInfoVec[round_ind].max_support / solver->getNumCols()
            : 0.,
          "%.6f",
          1e100
        ).c_str()
      ); count++;
      fprintf(cutrounds_logfile, "%s,", 
        stringValue(
          (boundInfoVec[round_ind].num_vpc > 0)
            ? 100. * cutInfoVec[round_ind].avg_support / solver->getNumCols()
            : 0.,
          "%.6f",
          1e100
        ).c_str()
      ); count++;
      fprintf(cutrounds_logfile, "%.20f,", vpc_gen_time_by_round[round_ind]); count++;
      fprintf(cutrounds_logfile, "%.20f,", vpc_apply_time_by_round[round_ind]); count++;
#ifdef CALC_COND_NUM
      //fprintf(cutrounds_logfile, "%s,", stringValue(vpc_cond_num1_by_round[round_ind], "%.20f").c_str()); count++;
      if (COMPUTE_COND_NUM) { fprintf(cutrounds_logfile, "%s,", stringValue(vpc_cond_num2_by_round[round_ind], "%.20f").c_str()); count++; }
#endif
      fprintf(cutrounds_logfile, "\n");
      assert(count == NUM_CUTROUND_INFO);
    } // print info from this round

    // Exit early if reached time limit
    if (timer.reachedTimeLimit(OverallTimeStatsName[OverallTimeStats::TOTAL_TIME], params.get(TIMELIMIT))) {
      printf("\n*** INFO: Reached time limit (current time = %f, time limit = %f).\n",
          timer.get_total_time(OverallTimeStatsName[OverallTimeStats::TOTAL_TIME]), params.get(TIMELIMIT));
      break;
    }

    // Exit early from rounds of cuts if no cuts generated or solver is not optimal
    if ((SHOULD_GENERATE_VPCS && vpcs_by_round[round_ind].sizeCuts() == 0)
        || (!SHOULD_GENERATE_VPCS && boundInfoVec[round_ind].num_gmic == 0)
        || !solver->isProvenOptimal()
        || isInfinity(std::abs(solver->getObjValue()))
        || exitReason == CglVPC::ExitReason::OPTIMAL_SOLUTION_FOUND_EXIT) {
      break;
    }
  } // loop over rounds of cuts
  if (round_ind < num_rounds) {
    num_rounds = round_ind+1;
  }

  printf(
      "\n## Finished VPC generation with %d VPCs and %d GMICs. ",
      boundInfo.num_vpc, boundInfo.num_gmic);
  printf(" Initial obj value: %s.",
      stringValue(boundInfo.lp_obj, "%1.6f").c_str());
  printf(" Final VPC obj value: %s.",
      stringValue(boundInfo.vpc_obj, "%1.6f").c_str());
  printf(" Final all cuts obj value: %s.",
      stringValue(boundInfo.all_cuts_obj, "%1.6f").c_str());
  printf(" Disj lb: %s.",
      stringValue(boundInfo.best_disj_obj, "%1.6f").c_str());
  printf(" ##\n");
  fflush(stdout);

  //====================================================================================================//
  // Save cuts (if requested), before branch-and-bound so they are kept even if B&B does not finish
  if (SAVE_CUTS) {
    const std::string cutfile = params.save_cuts_file;
    CutFileInfo toSave = savedCutFileInfo;
    toSave.rounds.resize(num_rounds);
    std::vector<OsiCuts> cutsToSave(vpcs_by_round.begin(), vpcs_by_round.begin() + num_rounds);
    std::string cut_io_error;
    if (writeCutsToFile(cutfile, toSave, cutsToSave, cut_io_error)) {
      printf("\n## Saved %d VPCs from %d round(s) to %s. ##\n", boundInfo.num_vpc, num_rounds, cutfile.c_str());
    } else {
      error_msg(errorstring, "Unable to save cuts to %s: %s.\n", cutfile.c_str(), cut_io_error.c_str());
      writeErrorToLog(errorstring, params.logfile);
      exit(1);
    }
  } // save cuts to file

  //====================================================================================================//
  // Do branch-and-bound experiments (if requested)
  if (params.get(BB_RUNS) != 0) {
    // Collect cuts from all rounds
    timer.start_timer(BB_TIME);
    runBBTests(params, &info_nocuts, &info_mycuts, &info_allcuts,
        params.get(stringParam::FILENAME), origSolver, params.get(doubleParam::IP_OBJ), // in the file's sense (#141)
        &vpcs, NULL);
    timer.end_timer(BB_TIME);
  }

  timer.end_timer(OverallTimeStats::TOTAL_TIME);

#ifdef PRINT_LP_WITH_CUTS
  // If num rows in solver is > # initial rows, print cut lp file
  if (solver->getNumRows() > origSolver->getNumRows()) {
    std::string fileWithCuts = filename_stub + "_cuts";
    // solver->writeMps(fileWithCuts.c_str());
    solver->writeLp(fileWithCuts.c_str());
  }
#endif

  // Print information from each round of cuts
  if (cutrounds_logfile != NULL) {
    fclose(cutrounds_logfile);
  } // print bound by round

  //====================================================================================================//
  // Do analyses in preparation for printing
  setCutInfo(cutInfo, num_rounds, cutInfoVec.data());
  analyzeStrength(params, 
      params.get(GOMORY) == 0 ? NULL : GMICSolver,
      params.get(GOMORY) <= 0 ? solver : VPCSolver, 
      params.get(GOMORY) >= 0 ? solver : allCutsSolver, 
      cutInfoGMICs, cutInfo, 
      params.get(GOMORY) == 0 ? NULL : &gmics, 
      &vpcs,
      boundInfo, cut_output);
  analyzeBB(params, info_nocuts, info_mycuts, info_allcuts, bb_output);
  
  //====================================================================================================//
  // Finish up
  return wrapUp(0, argc, argv);
} /* runVPC */

/**
 * @brief With --save_cuts, write a cut file with no rounds, for a run that ends before cuts are generated
 * (the LP optimum is integer, or the run only preprocesses), so that a later --load_cuts finds a file (#79)
 */
void saveEmptyCutFile() {
  if (params.save_cuts_file.empty()) {
    return;
  }
  CutFileInfo info;
  info.instance = instname;
  info.num_cols = solver->getNumCols();
  info.lp_obj = solver->getObjValue();
  std::string cut_io_error;
  if (writeCutsToFile(params.save_cuts_file, info, std::vector<OsiCuts>(), cut_io_error)) {
    printf("\n## Saved an empty cut file (no rounds of cuts) to %s. ##\n", params.save_cuts_file.c_str());
  } else {
    error_msg(errorstring, "Unable to save cuts to %s: %s.\n", params.save_cuts_file.c_str(), cut_io_error.c_str());
    writeErrorToLog(errorstring, params.logfile);
    exit(1);
  }
} /* saveEmptyCutFile */

/**
 * Call this early to print welcome message, etc.
 */
int startUp(int argc, char** argv) {
  int status = 0;
  exitReason = CglVPC::ExitReason::UNKNOWN;

  // Input handling
  printf("## V-Polyhedral Disjunctive Cuts ##\n");
  printf("# Aleksandr M. Kazachkov\n");
  printf("# Based on joint work with Egon Balas\n");
  for (int i = 0; i < argc; i++) {
    std::cout << argv[i] << " ";
  }
  std::cout << std::endl;

  time(&start_time_t);
  struct tm* start_timeinfo = localtime(&start_time_t);
  snprintf(start_time_string, sizeof(start_time_string) / sizeof(char), "%s", asctime(start_timeinfo));
  printf("Start time: %s\n", start_time_string);

  // Get host name
  {
    const int status = gethostname(hostname, HOST_NAME_MAX);
    if (status)
    {
      perror("gethostname");
      return EXIT_FAILURE;
    }
  }

  // Get CPU model
  {
#ifdef __linux__
    // File stream to read /proc/cpuinfo
    std::ifstream cpuInfoFile("/proc/cpuinfo");

    if (!cpuInfoFile.is_open()) {
      std::cerr << "Error opening /proc/cpuinfo" << std::endl;
    }

    // Iterate through each line in /proc/cpuinfo
    std::string line;
    while (std::getline(cpuInfoFile, line)) {
      // Search for the "model name" field
      size_t pos = line.find("model name");
      if (pos != std::string::npos) {
        // Extract the CPU model information
        cpu_model = line.substr(pos + 13); // 13 is the length of "model name    : "
        break;
      }
    }

    // Close the file
    cpuInfoFile.close();
#else
    cpu_model = "";
#endif
  }

  // Get CPU id
  {
#ifdef __linux__
    cpu_id = sched_getcpu();
#else
    cpu_id = -1;
#endif
  }
  

  /*
  printf("\n## Version Information ##\n");
#ifdef VPC_VERSION
  printf("# VPC Version %s\n", VPC_VERSION_STRING.substr(0,8).c_str());
#endif
#ifdef VPC_CBC_VERSION
  printf("# Cbc Version %s\n", CBC_VERSION_STRING.substr(0,8).c_str());
#endif
#ifdef VPC_CLP_VERSION
  printf("# Clp Version %s\n", CLP_VERSION_STRING.substr(0,8).c_str());
#endif
#ifdef USE_GUROBI
  printf("# Gurobi Version %s\n", GUROBI_VERSION_STRING.c_str());
#endif
#ifdef USE_CPLEX
  printf("# CPLEX Version %s\n", CPLEX_VERSION_STRING.c_str());
#endif
  printf("\n");
  */

  status = processArgs(argc, argv);
  if (status) { return status; }

  // Get instance file
  if (params.get(stringParam::FILENAME).empty()) {
    error_msg(errorstring,
        "No instance file provided. Use -f /path/to/instance.mps to specify the instance.\n");
    exit(1);
  }
  printf("Instance file: %s\n", params.get(stringParam::FILENAME).c_str());
  
  if (parseFilename(dir, instname, in_file_ext, params.get(stringParam::FILENAME), params.logfile) != 0) {
    error_msg(errorstring,
        "Unable to parse filename: %s. Found: dir=\"%s\", instname=\"%s\",ext=\"%s\".\n",
        params.get(stringParam::FILENAME).c_str(), dir.c_str(),
        instname.c_str(), in_file_ext.c_str());
    exit(1);
  }
  filename_stub = dir + "/" + instname;

  // Prepare logfile
  const std::string logname = params.get(stringParam::LOGFILE);
  bool logexists = false; 
  if (!logname.empty()) {
    logexists = fexists(logname.c_str());
    if (logexists) {
      // A log whose header an older binary wrote has no WORK columns; do not add them to its rows,
      // so the rows keep the header's number of fields (issue #154)
      std::ifstream logstream(logname);
      std::string line;
      log_has_work_columns = false;
      for (int i = 0; i < 2 && std::getline(logstream, line); i++) {
        if (line.find("AVG REF WORK") != std::string::npos) {
          log_has_work_columns = true;
        }
      }
      if (!log_has_work_columns) {
        warning_msg(warnstring, "The header of %s has no WORK columns (written by an older vpc); the work units of the B&B runs are not written to it.\n", logname.c_str());
      }
    }
    params.logfile = fopen(logname.c_str(), "a");
  }

  // Read opt value (if not yet inputted)
  if (!isInfinity(params.get(doubleParam::IP_OBJ))) {
    boundInfo.ip_obj = params.get(doubleParam::IP_OBJ);
  }
  if (isInfinity(boundInfo.ip_obj) && !params.get(stringParam::OPTFILE).empty()) {
    std::string optfile = params.get(stringParam::OPTFILE);
    std::string csvext = ".csv";
    if (optfile.size() > csvext.size() && optfile.compare(optfile.size()-csvext.size(), csvext.size(), csvext) == 0) {
  #ifdef TRACE
      fprintf(stdout, "Reading objective information from \"%s\".\n", optfile.c_str());
  #endif
      boundInfo.ip_obj = getObjValueFromFile(optfile, params.get(stringParam::FILENAME), params.logfile);
      params.set(doubleParam::IP_OBJ, boundInfo.ip_obj);
      fprintf(stdout, "Best known IP objective value is %s.\n", stringValue(boundInfo.ip_obj, "%f").c_str());
      if (isInfinity(boundInfo.ip_obj)) {
        warning_msg(warnstring, "Did not find objective value.\n");
      }
    }
  }
  // Read cuts now (if --load_cuts), so that the number of disjunctive terms from the file
  // is used for output file names and is what gets printed with the parameters (overriding -d)
  // A failure is reported below, after the log header and the instance/parameter values
  std::string cut_load_error = ""; // nonempty if loading failed
  if (!params.load_cuts_file.empty()) {
    const std::string cutfile = params.load_cuts_file;
    std::string cut_io_error;
    bool loaded = false;
    try {
      loaded = readCutsFromFile(cutfile, loadedCutFileInfo, loadedCuts, cut_io_error);
    } catch (const std::exception& e) { // e.g., out of memory
      cut_io_error = e.what();
    }
    if (!loaded) {
      error_msg(errorstring, "Unable to load cuts from %s: %s.\n", cutfile.c_str(), cut_io_error.c_str());
      cut_load_error = errorstring;
    } else if (!loadedCutFileInfo.rounds.empty()) {
      params.set(intParam::DISJ_TERMS, loadedCutFileInfo.rounds[0].num_disj_terms);
    }
  }

  if (params.logfile != NULL) {
    if (!logexists) {
      if (params.get(PREPROCESS) == 0) {
        printHeader(params, OverallTimeStatsName);
      } else {
        printPreprocessingHeader(params);
      }
    }
    fprintf(params.logfile, "%s,", instname.c_str());
    if (params.get(PREPROCESS) == 0) {
      printParams(params, params.logfile, 8); // only values
    }
    fflush(params.logfile);
  }

  if (!cut_load_error.empty()) {
    writeErrorToLog(cut_load_error, params.logfile);
    return EXIT_FAILURE;
  }

  return status;
} /* startUp */

/**
 * Close the logfile and print to it
 */
int wrapUp(int retCode, int argc, char** argv) {
  const int exitReasonInt = static_cast<int>(exitReason);

  time(&end_time_t);
  struct tm* end_timeinfo = localtime(&end_time_t);
  char end_time_string[25];
  snprintf(end_time_string, sizeof(end_time_string) / sizeof(char), "%s", asctime(end_timeinfo));

  FILE* logfile = params.logfile;
  if (logfile != NULL) {
    if (params.get(PREPROCESS) == 0) {
      // Bound and gap info
      printBoundAndGapInfo(boundInfo, params.logfile);
      // B&B info
      printSummaryBBInfo({info_nocuts, info_mycuts}, params.logfile, params.get(BB_RUNS) == 0);
      // Orig prob
      printOrigProbInfo(origSolver, params.logfile);
      // Post-cut prob
      printPostCutProbInfo(solver, cutInfoGMICs, cutInfo, params.logfile);
      // Disj info
      printDisjInfo(disjInfo, params.logfile);
      // Cut, obj, fail info
      printCutInfo(cutInfoGMICs, cutInfo, params.logfile);
      // Full B&B info
      printFullBBInfo({info_nocuts, info_mycuts}, params.logfile, params.get(BB_RUNS) == 0);
      // Print time info
      timer.print(params.logfile, 2); // only values
    } else {
    }

    // Print version information
// #ifdef CODE_VERSION
//     fprintf(logfile, "%s,", CODE_VERSION_STRING.substr(0,8).c_str());
// #else
//     fprintf(logfile, ",");
// #endif
#ifdef VPC_VERSION
    fprintf(logfile, "%s,", VPC_VERSION_STRING.substr(0,8).c_str());
#else
    fprintf(logfile, ",");
#endif
#ifdef VPC_CBC_VERSION
    fprintf(logfile, "%s,", CBC_VERSION_STRING.substr(0,8).c_str());
#else
    fprintf(logfile, ",");
#endif
#ifdef VPC_CLP_VERSION
    fprintf(logfile, "%s,", CLP_VERSION_STRING.substr(0,8).c_str());
#else
    fprintf(logfile, ",");
#endif
#ifdef USE_GUROBI
    fprintf(logfile, "%s,", GUROBI_VERSION_STRING.c_str());
#else
    fprintf(logfile, ",");
#endif
#ifdef USE_CPLEX
    fprintf(logfile, "%s,", CPLEX_VERSION_STRING.c_str());
#else
    fprintf(logfile, ",");
#endif
    // Data for the current run's host/processor
    fprintf(logfile, "%s,", hostname);
    fprintf(logfile, "%s,", cpu_model.c_str());
    fprintf(logfile, "%d,", cpu_id);
    // Data corresponding to "countExtraInfoEntries"
    fprintf(logfile, "%s,", CglVPC::ExitReasonName[exitReasonInt].c_str());
    fprintf(logfile, "%s,", end_time_string);
    fprintf(logfile, "%.f,", difftime(end_time_t, start_time_t));
    fprintf(logfile, "%s,", instname.c_str());
    // Gurobi work units of each B&B run, after the columns above so they keep their places (issue #154)
    if (params.get(PREPROCESS) == 0 && log_has_work_columns) {
      printWorkInfo({info_nocuts, info_mycuts}, logfile);
    }
    fprintf(logfile, "DONE\n");
    fclose(logfile); // closes params.logfile
    params.logfile = NULL; // so an error raised after this point is not written to the closed file
  }

#ifdef TRACE
  // Print parameters
  printf("\n## Parameter values ##\n");
  printParams(params, stdout, 7);
  printf("\n");
  printParams(params, stdout, 8);
  printf("\n");

  int NAME_WIDTH = 25;
  // Print time info
  printf("\n## Time information ##\n");
  for (int i = 0; i < NUM_TIME_STATS; i++) {
    std::string name = OverallTimeStatsName[i];
    if ((params.get(intParam::DISJ_TERMS) == 0) && (params.get(stringParam::DISJ_OPTIONS).empty()) && name.compare(0, 3, "VPC") == 0)
      continue; // skip VPC time stats
    if (params.get(intParam::BB_RUNS) == 0 && name.compare(0, 2, "BB") == 0)
      continue;
    printf("%-*.*s%s\n", NAME_WIDTH, NAME_WIDTH, (name).c_str(),
        stringValue(timer.get_time(name), "%.3f").c_str());
  }
#endif

  // Print results from adding cuts
  printf("%s", cut_output.c_str());

  // Print branch-and-bound results
  printf("%s", bb_output.c_str());

  printf("\n## Exiting VPC generation with reason %s. ##\n", CglVPC::ExitReasonName[exitReasonInt].c_str());
// #ifdef CODE_VERSION
//   printf("Code Version: %s\n", CODE_VERSION_STRING.substr(0,8).c_str());
// #endif
#ifdef VPC_VERSION
  printf("VPC Version: %s\n", VPC_VERSION_STRING.substr(0,8).c_str());
#endif
#ifdef VPC_CBC_VERSION
  printf("Cbc Version: %s\n", CBC_VERSION_STRING.substr(0,8).c_str());
#endif
#ifdef VPC_CLP_VERSION
  printf("Clp Version: %s\n", CLP_VERSION_STRING.substr(0,8).c_str());
#endif
#ifdef USE_GUROBI
  printf("Gurobi Version: %s\n", GUROBI_VERSION_STRING.c_str());
#endif
#ifdef USE_CPLEX
  printf("CPLEX Version: %s\n", CPLEX_VERSION_STRING.c_str());
#endif
  fprintf(stdout, "Hostname: %s\n", hostname);
  fprintf(stdout, "CPU Model: %s\n", cpu_model.c_str());
  fprintf(stdout, "CPU ID: %d\n", cpu_id);
  printf("Instance: %s\n", instname.c_str());
  if (!params.get(stringParam::LOGFILE).empty()) {
    printf("Log: %s\n", params.get(stringParam::LOGFILE).c_str());
  } else {
    printf("Log: stdout\n");
  }
  printf("Start time: %s\n", start_time_string);
  printf("End time: %s\n", end_time_string);
  printf("Elapsed time: %.f seconds\n", difftime(end_time_t, start_time_t));
  { // Print command used to repeat this run
    if (argc > 0) printf("Command: ");
    for (int i = 0; i < argc; i++) {
      printf("%s ", argv[i]);
    }
    if (argc > 0) printf("\n");
  }

  if (solver) {
    delete solver;
  }
  if (origSolver) {
    delete origSolver;
  }
  if (GMICSolver) {
    delete GMICSolver;
  }
  if (VPCSolver) {
    delete VPCSolver;
  }
  if (allCutsSolver) {
    delete allCutsSolver;
  }

  return retCode;
} /* wrapUp */

void doCustomRoundOfCuts(int round_ind, OsiCuts& vpcs, CglVPC& gen, int& num_disj) {
  printf("\n## Setting up disjunction(s) ##\n");

  gen.timer.start_timer(CglVPC::VPCTimeStatsName[static_cast<int>(CglVPC::VPCTimeStats::DISJ_GEN_TIME)]);
  DisjunctionSet* disjSet = new DisjunctionSet();
  CglVPC::ExitReason setDisjExitReason = setDisjunctions(disjSet, solver, params, VPCParametersNamespace::VPCMode::SPLITS);
  gen.timer.end_timer(CglVPC::VPCTimeStatsName[static_cast<int>(CglVPC::VPCTimeStats::DISJ_GEN_TIME)]);
  
  const int numDisj = disjSet->size();

  // If integer-optimal solution was found, all disjunctions but one will have been deleted
  if (setDisjExitReason == CglVPC::ExitReason::OPTIMAL_SOLUTION_FOUND_EXIT) {
    warning_msg(warnstr,
        "An integer (optimal) solution was found prior while getting disjunction. "
        "We will generate between n and 2n cuts, restricting the value of each variable.\n");
    const double* solution = disjSet->integer_sol.data();
    if (!solution) {
      error_msg(errorstring,
          "Though status is that optimal integer solution found, unable to find this solution.\n");
      writeErrorToLog(errorstring, params.logfile);
      exit(1);
    }
    for (int col = 0; col < solver->getNumCols(); col++) {
      const double val = solution[col];

      // Check which of the bounds needs to be fixed
      for (int b = 0; b < 2; b++) {
        if ((b == 0 && greaterThanVal(val, solver->getColLower()[col]))
            || (b == 1 && lessThanVal(val, solver->getColUpper()[col]))) {
          const double mult = (b == 0) ? 1. : -1.;
          const double el = mult * 1.;

          OsiRowCut currCut;
          currCut.setLb(mult * val);
          currCut.setRow(1, &col, &el, false);
          gen.addCut(currCut, vpcs,
              CglVPC::CutType::OPTIMALITY_CUT,
              CglVPC::ObjectiveType::ONE_SIDED,
              0);
        }
      }
    } // iterate over columns and add optimality cut if needed
    exitReason = CglVPC::ExitReason::OPTIMAL_SOLUTION_FOUND_EXIT;
    boundInfo.num_vpc += gen.num_cuts;
    updateCutInfo(cutInfoVec[round_ind], gen, &vpcs, params.get(EPS) / 2.);
  } // check if integer-optimal solution
  else if (setDisjExitReason == CglVPC::ExitReason::SUCCESS_EXIT && numDisj > 0) {
    const int cutLimit = std::ceil(
        gen.getCutLimit(params.get(CUTLIMIT),
            solver->getFractionalIndices().size()) / numDisj); // distribute cut limit over the disjunctions
    gen.setupRepeatedUse(true);
    for (Disjunction* disj : disjSet->disjunctions) {
      if (!disj)
        continue;
#ifdef TRACE
      printf("\n## Generating cuts from disj %s ##\n", disj->name.c_str());
#endif
      num_disj++;
      gen.params.set(CUTLIMIT, cutLimit);
      gen.setDisjunction(disj, false);
      gen.generateCuts(*solver, vpcs); // solution may change slightly due to enable factorization called in getProblemData...
      exitReason = gen.exitReason;
      boundInfo.num_vpc += gen.num_cuts;
      if (boundInfo.best_disj_obj < gen.disj()->best_obj)
        boundInfo.best_disj_obj = gen.disj()->best_obj;
      if (boundInfo.worst_disj_obj < gen.disj()->worst_obj)
        boundInfo.worst_disj_obj = gen.disj()->worst_obj;
      updateDisjInfo(disjInfo, num_disj, gen);
      updateCutInfo(cutInfoVec[round_ind], gen, &vpcs, params.get(EPS) / 2.);
    }
    gen.setupRepeatedUse(false);
  }  // if successful generation of disjunction, generate cuts
  else if (setDisjExitReason == CglVPC::ExitReason::NO_DISJUNCTION_EXIT) {
    // Do nothing
    exitReason = CglVPC::ExitReason::NO_DISJUNCTION_EXIT;
  }
  else {
    error_msg(errorstring, "Unknown exit reason (%s) from setDisjunctions.\n", CglVPC::ExitReasonName[static_cast<int>(setDisjExitReason)].c_str());
    writeErrorToLog(errorstring, params.logfile);
    exit(1);
  }

  if (disjSet) {
    delete disjSet;
  }
} /* doCustomRoundOfCuts */

/**
 * See params.hpp for descriptions of the parameters
 */
int processArgs(int argc, char** argv) {
  // Handle inputs
  // struct option declared in getopt.h
  // name: name of the long option
  // has_arg: 0,1,2 for none, required, or optional
  // *flag: how results are returned; if NULL, getopt_long() returns val (e.g., can be the equivalent short option character), and o/w getopt_long() returns 0, and flag points to a var which is set to val if the option is found, but left unchanged if the option is not found
  // val: value to return, or to load into the variable pointed to by flag
  const char* const short_opts = "b:B:c:d:D:f:F:g:hi:l:m:o:r:R:s:S:t:T:v:";
  const struct option long_opts[] =
  {
      {"away",                  required_argument, 0, 'a'*'2'},
      {"bb_runs",               required_argument, 0, 'b'},
      {"bb_mode",               required_argument, 0, 'b'*'1'},
      {"bb_strategy",           required_argument, 0, 'B'},
      {"bb_timelimit",          required_argument, 0, 'B'*'0'},
      {"cbc",                   required_argument, 0, 'B'*'1'*'1'},
      {"cplex",                 required_argument, 0, 'B'*'1'*'2'},
      {"gurobi",                required_argument, 0, 'B'*'1'*'3'},
      {"user_cuts",             required_argument, 0, 'B'*'2'},
      {"use_best_bound",        required_argument, 0, 'B'*'3'},
      {"bb_all_cuts",           required_argument, 0, 'B'*'4'},
      {"bb_gmics",              required_argument, 0, 'B'*'5'},
      {"bb_heuristics",         required_argument, 0, 'B'*'6'},
      {"bb_presolve",           required_argument, 0, 'B'*'7'},
      {"bb_strong_branching",   required_argument, 0, 'B'*'8'},
      {"bb_vpcs_as_rows",       required_argument, 0, 'B'*'9'},
      {"cutlimit",              required_argument, 0, 'c'},
      {"disj_terms",            required_argument, 0, 'd'},
      {"disj_options",          required_argument, 0, 'D'},
      {"file",                  required_argument, 0, 'f'},
      {"gomory",                required_argument, 0, 'g'},
      {"help",                  no_argument,       0, 'h'},
      {"ip_obj",                required_argument, 0, 'i'},
      {"load_cuts",             required_argument, 0, 'k'*'2'},
      {"logfile",               required_argument, 0, 'l'},
      {"max_support_rel",       required_argument, 0, 'm'*'1'},
      {"max_num_hot_start_viol",required_argument, 0, 'm'*'2'},
      {"mode",                  required_argument, 0, 'm'},
      {"optfile",               required_argument, 0, 'o'},
      {"partial_bb_strategy",   required_argument, 0, 's'},
      {"partial_bb_num_strong", required_argument, 0, 'S'},
      {"partial_bb_keep_pruned",required_argument, 0, 'F'}, // older name for --save_full_tree
      {"partial_bb_timelimit",  required_argument, 0, 'T'},
      {"preprocess",            required_argument, 0, 'p'*'1'},
      {"random_seed",           required_argument, 0, 'r'*'1'},
      {"rounds",                required_argument, 0, 'r'},
      {"prlp_timelimit",        required_argument, 0, 'R'},
      {"save_cuts",             required_argument, 0, 'k'*'1'},
      {"save_full_tree",        required_argument, 0, 'F'},
      {"solfile",               required_argument, 0, 's'*'1'},
      {"temp",                  required_argument, 0, 't'*'1'},
      {"tikz",                  required_argument, 0, 't'*'2'},
      {"timelimit",             required_argument, 0, 't'},
      {"tmp_folder",            required_argument, 0, 't'*'3'},
      {"use_all_ones",          required_argument, 0, 'u'*'1'},
      {"use_disj_lb",           required_argument, 0, 'u'*'2'},
      {"use_iter_bilinear",     required_argument, 0, 'u'*'3'},
      {"use_tight_points",      required_argument, 0, 'u'*'4'},
      {"use_tight_rays",        required_argument, 0, 'u'*'5'},
      {"use_unit_vectors",      required_argument, 0, 'u'*'6'},
      {"verbosity",             required_argument, 0, 'v'},
      {nullptr, no_argument, nullptr, 0}
  };

  int inp;
  int status = 0;
  while ((inp = getopt_long(argc, argv, short_opts, long_opts, nullptr)) != -1) {
    switch (inp) {
      case 'a'*'2': {
                      double val;
                      doubleParam param = doubleParam::AWAY;
                      if (!parseDouble(optarg, val)) {
                        error_msg(errorstring, "Error reading %s. Given value: %s.\n", params.name(param).c_str(), optarg);
                        exit(1);
                      }
                      params.set(param, val);
                      break;
                    }
      case 'b': {
                  int val;
                  intParam param = intParam::BB_RUNS;
                  if (!parseInt(optarg, val)) {
                    error_msg(errorstring, "Error reading %s. Given value: %s.\n", params.name(param).c_str(), optarg);
                    exit(1);
                  }
                  params.set(param, val);
                  break;
                }
      case 'b'*'1': {
                  int val;
                  intParam param = intParam::BB_MODE;
                  if (!parseInt(optarg, val)) {
                    error_msg(errorstring, "Error reading %s. Given value: %s.\n", params.name(param).c_str(), optarg);
                    exit(1);
                  }
                  if (val >= 100) {
                    error_msg(errorstring, "Branch-and-bound with GMICs (hundreds digit of --bb_mode) is not supported. Given value: %s. Use 0, 1, 10, or 11.\n", optarg);
                    exit(1);
                  }
                  params.set(param, val);
                  break;
                }
      case 'B': {
                  int val;
                  intParam param = intParam::BB_STRATEGY;
                  if (!parseInt(optarg, val)) {
                    error_msg(errorstring, "Error reading %s. Given value: %s.\n", params.name(param).c_str(), optarg);
                    exit(1);
                  }
                  params.set(param, val);
                  if (use_bb_option(val, BB_Strategy_Options::gurobi)) {
#ifndef USE_GUROBI
                    error_msg(errorstring, "Requesting to use Gurobi, but macro USE_GUROBI not set.\n");
                    exit(1);
#endif
                  }
                  if (use_bb_option(val, BB_Strategy_Options::cplex)) {
#ifndef USE_CPLEX
                    error_msg(errorstring, "Requesting to use CPLEX, but macro USE_CPLEX not set.\n");
                    exit(1);
#endif
                  }
                  break;
                }
      case 'B'*'0': {
                  double val;
                  doubleParam param = doubleParam::BB_TIMELIMIT;
                  if (!parseDouble(optarg, val)) {
                    error_msg(errorstring, "Error reading %s. Given value: %s.\n", params.name(param).c_str(), optarg);
                    exit(1);
                  }
                  params.set(param, val);
                  break;
                }
      case 'B'*'1'*'1': {
                  intParam param = intParam::BB_STRATEGY;
                  int val;
                  if (!parseInt(optarg, val) || (val != 0 && val != 1)) {
                    error_msg(errorstring, "Error reading binary parameter cbc. Given value: %s.\n", optarg);
                    exit(1);
                  }
                  switch (val) {
                    case 0:
                      val = disable_bb_option(params.get(param), BB_Strategy_Options::cbc);
                      break;
                    case 1:
                      val = enable_bb_option(params.get(param), BB_Strategy_Options::cbc);
                      val = disable_bb_option(val, BB_Strategy_Options::cplex);
                      val = disable_bb_option(val, BB_Strategy_Options::gurobi);
                      break;
                  }
                  params.set(param, val);
                  break;
                }
      case 'B'*'1'*'2': {
                  intParam param = intParam::BB_STRATEGY;
                  int val;
                  if (!parseInt(optarg, val) || (val != 0 && val != 1)) {
                    error_msg(errorstring, "Error reading binary parameter cplex. Given value: %s.\n", optarg);
                    exit(1);
                  }
                  switch (val) {
                    case 0:
                      val = disable_bb_option(params.get(param), BB_Strategy_Options::cplex);
                      break;
                    case 1:
                      val = enable_bb_option(params.get(param), BB_Strategy_Options::cplex);
                      val = disable_bb_option(val, BB_Strategy_Options::cbc);
                      val = disable_bb_option(val, BB_Strategy_Options::gurobi);
                      break;
                  }
                  params.set(param, val);
                  break;
                }
      case 'B'*'1'*'3': {
                  intParam param = intParam::BB_STRATEGY;
                  int val;
                  if (!parseInt(optarg, val) || (val != 0 && val != 1)) {
                    error_msg(errorstring, "Error reading binary parameter gurobi. Given value: %s.\n", optarg);
                    exit(1);
                  }
                  switch (val) {
                    case 0:
                      val = disable_bb_option(params.get(param), BB_Strategy_Options::gurobi);
                      break;
                    case 1:
                      val = enable_bb_option(params.get(param), BB_Strategy_Options::gurobi);
                      val = disable_bb_option(val, BB_Strategy_Options::cbc);
                      val = disable_bb_option(val, BB_Strategy_Options::cplex);
                      break;
                  }
                  params.set(param, val);
                  break;
                }
      case 'B'*'2': {
                  intParam param = intParam::BB_STRATEGY;
                  int val;
                  if (!parseInt(optarg, val) || (val != 0 && val != 1)) {
                    error_msg(errorstring, "Error reading binary parameter user_cuts. Given value: %s.\n", optarg);
                    exit(1);
                  }
                  switch (val) {
                    case 0:
                      val = disable_bb_option(params.get(param), BB_Strategy_Options::user_cuts);
                      break;
                    case 1:
                      val = enable_bb_option(params.get(param), BB_Strategy_Options::user_cuts);
                      break;
                  }
                  params.set(param, val);
                  break;
                }
      case 'B'*'3': {
                  intParam param = intParam::BB_STRATEGY;
                  int val;
                  if (!parseInt(optarg, val) || (val != 0 && val != 1)) {
                    error_msg(errorstring, "Error reading binary parameter use_best_bound. Given value: %s.\n", optarg);
                    exit(1);
                  }
                  switch (val) {
                    case 0:
                      val = disable_bb_option(params.get(param), BB_Strategy_Options::use_best_bound);
                      break;
                    case 1:
                      val = enable_bb_option(params.get(param), BB_Strategy_Options::use_best_bound);
                      break;
                  }
                  params.set(param, val);
                  break;
                }
      case 'B'*'4': {
                  int val;
                  intParam param = intParam::BB_STRATEGY;
                  if (!parseInt(optarg, val) || (val != 0 && val != 1)) {
                    error_msg(errorstring, "Error reading binary parameter bb_all_cuts. Given value: %s.\n", optarg);
                    exit(1);
                  }
                  switch (val) {
                    case 0:
                      val = enable_bb_option(params.get(param), BB_Strategy_Options::all_cuts_off);
                      val = disable_bb_option(val, BB_Strategy_Options::all_cuts_on);
                      break;
                    case 1:
                      val = enable_bb_option(params.get(param), BB_Strategy_Options::all_cuts_on);
                      val = disable_bb_option(val, BB_Strategy_Options::all_cuts_off);
                      break;
                  }
                  params.set(param, val);
                  break;
                }
      case 'B'*'5': {
                  int val;
                  intParam param = intParam::BB_STRATEGY;
                  if (!parseInt(optarg, val) || (val != 0 && val != 1)) {
                    error_msg(errorstring, "Error reading binary parameter bb_gmics. Given value: %s.\n", optarg);
                    exit(1);
                  }
                  switch (val) {
                    case 0:
                      val = enable_bb_option(params.get(param), BB_Strategy_Options::gmics_off);
                      val = disable_bb_option(val, BB_Strategy_Options::gmics_on);
                      break;
                    case 1:
                      val = enable_bb_option(params.get(param), BB_Strategy_Options::gmics_on);
                      val = disable_bb_option(val, BB_Strategy_Options::gmics_off);
                      break;
                  }
                  params.set(param, val);
                  break;
                }
      case 'B'*'6': {
                  int val;
                  intParam param = intParam::BB_STRATEGY;
                  if (!parseInt(optarg, val) || (val != 0 && val != 1)) {
                    error_msg(errorstring, "Error reading binary parameter bb_heuristics. Given value: %s.\n", optarg);
                    exit(1);
                  }
                  switch (val) {
                    case 0:
                      val = enable_bb_option(params.get(param), BB_Strategy_Options::heuristics_off);
                      val = disable_bb_option(val, BB_Strategy_Options::heuristics_on);
                      break;
                    case 1:
                      val = enable_bb_option(params.get(param), BB_Strategy_Options::heuristics_on);
                      val = disable_bb_option(val, BB_Strategy_Options::heuristics_off);
                      break;
                  }
                  params.set(param, val);
                  break;
                }
      case 'B'*'7': {
                  int val;
                  intParam param = intParam::BB_STRATEGY;
                  if (!parseInt(optarg, val) || (val != 0 && val != 1)) {
                    error_msg(errorstring, "Error reading binary parameter bb_presolve. Given value: %s.\n", optarg);
                    exit(1);
                  }
                  switch (val) {
                    case 0:
                      val = enable_bb_option(params.get(param), BB_Strategy_Options::presolve_off);
                      val = disable_bb_option(val, BB_Strategy_Options::presolve_on);
                      break;
                    case 1:
                      val = enable_bb_option(params.get(param), BB_Strategy_Options::presolve_on);
                      val = disable_bb_option(val, BB_Strategy_Options::presolve_off);
                      break;
                  }
                  params.set(param, val);
                  break;
                }
      case 'B'*'8': {
                  int val;
                  intParam param = intParam::BB_STRATEGY;
                  if (!parseInt(optarg, val) || (val != 0 && val != 1)) {
                    error_msg(errorstring, "Error reading binary parameter bb_strong_branching. Given value: %s.\n", optarg);
                    exit(1);
                  }
                  switch (val) {
                    case 0:
                      val = disable_bb_option(params.get(param), BB_Strategy_Options::strong_branching_on);
                      break;
                    case 1:
                      val = enable_bb_option(params.get(param), BB_Strategy_Options::strong_branching_on);
                      break;
                  }
                  params.set(param, val);
                  break;
                }
      case 'B'*'9': {
                  int val;
                  intParam param = intParam::BB_STRATEGY;
                  if (!parseInt(optarg, val) || (val != 0 && val != 1)) {
                    error_msg(errorstring, "Error reading binary parameter bb_vpcs_as_rows. Given value: %s.\n", optarg);
                    exit(1);
                  }
                  switch (val) {
                    case 0:
                      val = disable_bb_option(params.get(param), BB_Strategy_Options::vpcs_as_rows);
                      break;
                    case 1:
                      val = enable_bb_option(params.get(param), BB_Strategy_Options::vpcs_as_rows);
                      break;
                  }
                  params.set(param, val);
                  break;
                }
      case 'c': {
                  int val;
                  intParam param = intParam::CUTLIMIT;
                  if (!parseInt(optarg, val)) {
                    error_msg(errorstring, "Error reading %s. Given value: %s.\n", params.name(param).c_str(), optarg);
                    exit(1);
                  }
                  params.set(param, val);
                  break;
                }
      case 'd': {
                  int val;
                  intParam param = intParam::DISJ_TERMS;
                  if (!parseInt(optarg, val)) {
                    error_msg(errorstring, "Error reading %s. Given value: %s.\n", params.name(param).c_str(), optarg);
                    exit(1);
                  }
                  params.set(param, val);
                  break;
                }
      case 'D': {
                  params.set(stringParam::DISJ_OPTIONS, optarg);
                  break;
                }
      case 'f': {
                  params.set(stringParam::FILENAME, optarg);
                  break;
                }
      case 'g': {
                  int val;
                  intParam param = intParam::GOMORY;
                  if (!parseInt(optarg, val)) {
                    error_msg(errorstring, "Error reading %s. Given value: %s.\n", params.name(param).c_str(), optarg);
                    exit(1);
                  }
                  params.set(param, val);
                  break;
                }
      case 'i': {
                 double val;
                 doubleParam param = doubleParam::IP_OBJ;
                 if (!parseDouble(optarg, val)) {
                   error_msg(errorstring, "Error reading %s. Given value: %s.\n", params.name(param).c_str(), optarg);
                   exit(1);
                 }
                 params.set(param, val);
                 break;
               }
      case 'l': {
                  params.set(stringParam::LOGFILE, optarg);
                  break;
                }
      case 'm': {
                 int val;
                 intParam param = intParam::MODE;
                 if (!parseInt(optarg, val)) {
                   error_msg(errorstring, "Error reading %s. Given value: %s.\n", params.name(param).c_str(), optarg);
                   exit(1);
                 }
                 params.set(param, val);
                 break;
               }
      case 'm'*'1': {
                      double val;
                      doubleParam param = doubleParam::MAX_SUPPORT_REL;
                      if (!parseDouble(optarg, val)) {
                        error_msg(errorstring, "Error reading %s. Given value: %s.\n", params.name(param).c_str(), optarg);
                        exit(1);
                      }
                      params.set(param, val);
                      break;
                    }
      case 'm'*'2': {
                 int val;
                 intParam param = intParam::MAX_NUM_HOT_START_VIOL;
                 if (!parseInt(optarg, val)) {
                   error_msg(errorstring, "Error reading %s. Given value: %s.\n", params.name(param).c_str(), optarg);
                   exit(1);
                 }
                 params.set(param, val);
                 break;
               }
      case 'o': {
                  params.set(stringParam::OPTFILE, optarg);
                  break;
                }
      case 's'*'1': {
                      params.set(stringParam::SOLFILE, optarg);
                      break;
                    }
      case 't'*'3': {
                      // Empty value = default (/tmp); otherwise an existing directory we can create files in,
                      // without a comma (it is printed in the csv log)
                      if (optarg[0] != '\0') {
                        struct stat folder_info;
                        if (stat(optarg, &folder_info) != 0 || !S_ISDIR(folder_info.st_mode)
                            || access(optarg, W_OK | X_OK) != 0) {
                          error_msg(errorstring, "Error reading %s: %s is not a writable directory.\n", params.name(stringParam::TMPFOLDER).c_str(), optarg);
                          exit(1);
                        }
                        if (strchr(optarg, ',') != NULL) {
                          error_msg(errorstring, "Error reading %s: %s contains a comma.\n", params.name(stringParam::TMPFOLDER).c_str(), optarg);
                          exit(1);
                        }
                      }
                      params.set(stringParam::TMPFOLDER, optarg);
                      break;
                    }
      case 'k'*'1': {
                      params.save_cuts_file = optarg;
                      break;
                    }
      case 'k'*'2': {
                      params.load_cuts_file = optarg;
                      break;
                    }
      case 's': {
                  int val;
                  intParam param = intParam::PARTIAL_BB_STRATEGY;
                  if (!parseInt(optarg, val)) {
                    error_msg(errorstring, "Error reading %s. Given value: %s.\n", params.name(param).c_str(), optarg);
                    exit(1);
                  }
                  params.set(param, val);
                  break;
                }
      case 'S': {
                  int val;
                  intParam param = intParam::PARTIAL_BB_NUM_STRONG;
                  if (!parseInt(optarg, val)) {
                    error_msg(errorstring, "Error reading %s. Given value: %s.\n", params.name(param).c_str(), optarg);
                    exit(1);
                  }
                  params.set(param, val);
                  break;
                }
      case 'F': {
                  int val;
                  intParam param = intParam::PARTIAL_BB_KEEP_PRUNED_NODES;
                  if (!parseInt(optarg, val)) {
                    error_msg(errorstring, "Error reading %s. Given value: %s.\n", params.name(param).c_str(), optarg);
                    exit(1);
                  }
                  params.set(param, val);
                  break;
                }
      case 'T': {
                  double val;
                  doubleParam param = doubleParam::PARTIAL_BB_TIMELIMIT;
                  if (!parseDouble(optarg, val)) {
                    error_msg(errorstring, "Error reading %s. Given value: %s.\n", params.name(param).c_str(), optarg);
                    exit(1);
                  }
                  params.set(param, val);
                  break;
                }
      case 'p'*'1': {
                  int val;
                  intParam param = intParam::PREPROCESS;
                  if (!parseInt(optarg, val)) {
                    error_msg(errorstring, "Error reading %s. Given value: %s.\n", params.name(param).c_str(), optarg);
                    exit(1);
                  }
                  params.set(intParam::PREPROCESS, val);
                  params.set(intParam::BB_RUNS, 1);
                  params.set(intParam::BB_MODE, 001);
                  const int base_bb_strategy =
                    get_bb_option_value({
                        BB_Strategy_Options::user_cuts,
                        BB_Strategy_Options::presolve_off
                    });
#ifdef USE_GUROBI
                  params.set(intParam::BB_STRATEGY,
                      base_bb_strategy + get_bb_option_value({BB_Strategy_Options::gurobi})
                  ); // previously 10776
#elif USE_CPLEX
                  params.set(intParam::BB_STRATEGY,
                      base_bb_strategy + get_bb_option_value({BB_Strategy_Options::cplex})
                  ); // previously 10772
#elif USE_CBC
                  params.set(intParam::BB_STRATEGY,
                      base_bb_strategy + get_bb_option_value({BB_Strategy_Options::cbc})
                  ); // previously 10770
#else
                  params.set(intParam::BB_STRATEGY,
                      base_bb_strategy + get_bb_option_value({BB_Strategy_Options::off})
                  ); // previously 10768
#endif
                  params.set(doubleParam::TIMELIMIT, 7200);
                  break;
                }
      case 'R': {
                  double val;
                  doubleParam param = doubleParam::PRLP_TIMELIMIT;
                  if (!parseDouble(optarg, val)) {
                    error_msg(errorstring, "Error reading %s. Given value: %s.\n", params.name(param).c_str(), optarg);
                    exit(1);
                  }
                  params.set(param, val);
                  break;
                }
      case 'r': {
                   int val;
                   intParam param = intParam::ROUNDS;
                   if (!parseInt(optarg, val)) {
                     error_msg(errorstring, "Error reading %s. Given value: %s.\n", params.name(param).c_str(), optarg);
                     exit(1);
                   }
                   params.set(param, val);
                   break;
                 }
      case 'r'*'1': {
                      int val;
                      intParam param = intParam::RANDOM_SEED;
                      if (!parseInt(optarg, val)) {
                        error_msg(errorstring, "Error reading %s. Given value: %s.\n", params.name(param).c_str(), optarg);
                        exit(1);
                      }
                      params.set(param, val);
                      break;
                    }
      case 't'*'1': {
                      int val;
                      intParam param = intParam::TEMP;
                      if (!parseInt(optarg, val)) {
                        error_msg(errorstring, "Error reading %s. Given value: %s.\n", params.name(param).c_str(), optarg);
                        exit(1);
                      }

                      // Validate temp parameter when tikz_string is being used
                      if (use_temp_option(std::abs(val), TempOptions::GEN_TIKZ_STRING_WITH_VPCS)
                          || use_temp_option(std::abs(val), TempOptions::GEN_TIKZ_STRING_WITH_GMICS)
                          || use_temp_option(std::abs(val), TempOptions::GEN_TIKZ_STRING_AND_RETURN)
                          || use_temp_option(std::abs(val), TempOptions::GEN_TIKZ_STRING_AND_EXIT)) {
                        val = enable_temp_option(val, TempOptions::GEN_TIKZ_STRING); // TODO ensure this works with negative values
                      }

                      params.set(param, val);
                      break;
                    }
      case 't'*'2': {
                      intParam param = intParam::TEMP;
                      int val = params.get(param); // old param value, so we do not overwrite it
                      if (strcmp(optarg, "GEN_TIKZ_STRING") == 0) {
                        val = enable_temp_option(val, TempOptions::GEN_TIKZ_STRING);
                      }
                      else if (strcmp(optarg, "GEN_TIKZ_STRING_WITH_VPCS") == 0) {
                        val = enable_temp_option(val, TempOptions::GEN_TIKZ_STRING_WITH_VPCS);
                        val = enable_temp_option(val, TempOptions::GEN_TIKZ_STRING);
                      }
                      else if (strcmp(optarg, "GEN_TIKZ_STRING_WITH_GMICS") == 0) {
                        val = enable_temp_option(val, TempOptions::GEN_TIKZ_STRING_WITH_GMICS);
                        val = enable_temp_option(val, TempOptions::GEN_TIKZ_STRING);
                      }
                      else if (strcmp(optarg, "GEN_TIKZ_STRING_AND_RETURN") == 0) {
                        val = enable_temp_option(val, TempOptions::GEN_TIKZ_STRING_AND_RETURN);
                        val = enable_temp_option(val, TempOptions::GEN_TIKZ_STRING);
                      }
                      else if (strcmp(optarg, "GEN_TIKZ_STRING_AND_EXIT") == 0) {
                        val = enable_temp_option(val, TempOptions::GEN_TIKZ_STRING_AND_EXIT);
                        val = enable_temp_option(val, TempOptions::GEN_TIKZ_STRING);
                      }
                      else {
                        error_msg(errorstring,
                            "Error reading %s. Given value: %s. Possible values can be found in VPCParameters.hpp under the enum class TempOptions.\n",
                            "tikz parameter", optarg);
                        exit(1);
                      }

                      params.set(param, val);
                      break;
                    }
      case 't': {
                  double val;
                  doubleParam param = doubleParam::TIMELIMIT;
                  if (!parseDouble(optarg, val)) {
                    error_msg(errorstring, "Error reading %s. Given value: %s.\n", params.name(param).c_str(), optarg);
                    exit(1);
                  }
                  params.set(param, val);
                  break;
                }
      case 'u'*'1': {
                      int val;
                      intParam param = intParam::USE_ALL_ONES;
                      if (!parseInt(optarg, val)) {
                        error_msg(errorstring, "Error reading %s. Given value: %s.\n", params.name(param).c_str(), optarg);
                        exit(1);
                      }
                      params.set(param, val);
                      break;
                    }
      case 'u'*'2': {
                      int val;
                      intParam param = intParam::USE_DISJ_LB;
                      if (!parseInt(optarg, val)) {
                        error_msg(errorstring, "Error reading %s. Given value: %s.\n", params.name(param).c_str(), optarg);
                        exit(1);
                      }
                      params.set(param, val);
                      break;
                    }
      case 'u'*'3': {
                      int val;
                      intParam param = intParam::USE_ITER_BILINEAR;
                      if (!parseInt(optarg, val)) {
                        error_msg(errorstring, "Error reading %s. Given value: %s.\n", params.name(param).c_str(), optarg);
                        exit(1);
                      }
                      params.set(param, val);
                      break;
                    }
      case 'u'*'4': {
                      int val;
                      intParam param = intParam::USE_TIGHT_POINTS;
                      if (!parseInt(optarg, val)) {
                        error_msg(errorstring, "Error reading %s. Given value: %s.\n", params.name(param).c_str(), optarg);
                        exit(1);
                      }
                      params.set(param, val);
                      break;
                    }
      case 'u'*'5': {
                      int val;
                      intParam param = intParam::USE_TIGHT_RAYS;
                      if (!parseInt(optarg, val)) {
                        error_msg(errorstring, "Error reading %s. Given value: %s.\n", params.name(param).c_str(), optarg);
                        exit(1);
                      }
                      params.set(param, val);
                      break;
                    }
      case 'u'*'6': {
                      int val;
                      intParam param = intParam::USE_UNIT_VECTORS;
                      if (!parseInt(optarg, val)) {
                        error_msg(errorstring, "Error reading %s. Given value: %s.\n", params.name(param).c_str(), optarg);
                        exit(1);
                      }
                      params.set(param, val);
                      break;
                    }
      case 'v': {
                   int val;
                   intParam param = intParam::VERBOSITY;
                   if (!parseInt(optarg, val)) {
                     error_msg(errorstring, "Error reading %s. Given value: %s.\n", params.name(param).c_str(), optarg);
                     exit(1);
                   }
                   params.set(param, val);
                   break;
                 }
      case 'h':
      case '?':
      default: {
                 // print help
                std::string helpstring;
                helpstring += "\n## DESCRIPTION ##\n";
                helpstring += "Code for generating V-polyhedral disjunctive cuts.\n";
                helpstring += "\n## OPTIONS ##\n";
                helpstring += "-h, --help\n\tPrint this help message.\n";
                helpstring += "--preprocess\n\tSet default preprocessing options (temp=1, bb_mode=001, bb_runs=7, timelimit=7200).\n";
                helpstring += "--temp\n\tSet temporary options (e.g., value of 1 = do preprocessing on instance).\n";
                helpstring += "\n# Input/output #\n";
                helpstring += "-f file, --file=file\n\tFilename.\n";
                helpstring += "-i val, --ip_obj=val\n\tValue of integer optimum for this instance (takes precedence over -o/--optfile).\n";
                helpstring += "-l logfile, --logfile=logfile\n\tWhere to print log messages.\n";
                helpstring += "-o optfile, --optfile=optfile\n\tWhere to find integer optimum value information (a csv file formatted as \"instance_name,value\" on each row, or a .sol/.mst file to be read by CPLEX/Gurobi).\n";
                helpstring += "--solfile=solfile\n\tWhere to find integer optimum solution information (e.g., a mst/sol file produced by Gurobi/CPLEX/etc).\n";
                helpstring += "--save_cuts=file\n\tAfter all rounds of cut generation (and before any branch-and-bound runs), write the VPCs to this file (gzip-compressed if the name ends in .gz).\n";
                helpstring += "--load_cuts=file\n\tRead VPCs from this file (written with --save_cuts) instead of generating them; DISJ_TERMS is taken from the file, and VPC_GEN_TIME is then only the time to load.\n";
                helpstring += "--tmp_folder=folder\n\tFolder for temporary files, such as the copy of the problem read by Gurobi/CPLEX (empty or omitted: /tmp). Must be a writable directory whose name has no comma.\n";
                helpstring += "-v level, --verbosity=level\n\tVerbosity level (0: print little, 1: let solver output be visible).\n";
                helpstring += "\n# General VPC options #\n";
                helpstring += "-c num cuts, --cutlimit=num cuts\n\tMaximum number of cuts to generate (0+ = as given, -k = k * # fractional variables at root).\n";
                helpstring += "-d num terms, --disj_terms=num terms\n\tMaximum number of disjunctive terms or disjunctions to generate (depending on mode). For a partial b&b tree, the tree stops when it has this many active leaves; with -F 1, the pruned, infeasible, and complement terms are saved on top of these.\n";
                helpstring += "--disj_options={num_terms1, num_terms2,...}\n\tNumber of terms to use in each round.\n";
                helpstring += "-g -1/0/1, --gomory=-1/0/1\n\t0: do not use Gomory cuts before generating VPCs, +/-1: generate Gomory cuts before generating VPCs (-1: only gen, +1: also apply to LP).\n";
                helpstring += "-m mode, --mode=mode\n\tMode for generating disjunction(s). 0: partial b&b tree, 1: splits, 2: crosses (not implemented), 3: custom, 4: do set of disj_terms.\n";
                helpstring += "-r num rounds, --rounds=num rounds\n\tNumber of rounds of cuts to apply.\n";
                helpstring += "-R num seconds, --prlp_timelimit=num seconds\n\tNumber of seconds allotted for solving the PRLP.\n";
                helpstring += "-t num seconds, --timelimit=num seconds\n\tTotal number of seconds allotted for cut generation.\n";
                helpstring += "\n# Partial branch-and-bound options #\n";
                helpstring += "-s strategy, --partial_bb_strategy=strategy\n\tPartial branch-and-bound strategy; this is a complicated parameter, and the user should check params.hpp for the description.\n";
                helpstring += "-S num strong, --partial_bb_num_strong=num strong\n\tNumber of candidates for strong branching to consider during the creation of the partial branch-and-bound tree.\n";
                helpstring += "-T num seconds, --partial_bb_timelimit=num seconds\n\tTotal number of seconds allotted for generating the partial branch-and-bound tree.\n";
                helpstring += "-F 0/1, --save_full_tree=0/1 (or --partial_bb_keep_pruned=0/1)\n\tWhether to (1) save all leaves of the partial branch-and-bound tree as disjunctive terms (including pruned and infeasible ones, and the other sides of bounds tightened by strong branching), so that the terms form a full binary tree, or (0) only those required to generate VPCs. The tree branches the same either way: -d counts only its active leaves, so with 1 there are usually more terms than -d (the total is printed and is NUM DISJ TERMS in the log; NUM ACTIVE LEAF TERMS, NUM PRUNED TERMS, and NUM INFEASIBLE TERMS give the parts).\n";
                helpstring += "--tikz=[GEN_TIKZ_STRING | GEN_TIKZ_STRING_WITH_VPCS | ... ]\n\tWhether to generate code that prints tree used in partial b&b tree.\n";
                helpstring += "\n# Objective options #\n";
                helpstring += "--use_all_ones=0/1\n\tUse all ones objective.\n";
                helpstring += "--use_disj_lb=0/1\n\tUse disjunctive lower bound objective.\n";
                helpstring += "--use_iter_bilinear=num iters to do\n\tNumber of iterations to do in iterative bilinear procedure (1 = cut off the optimal post-SIC point).\n";
                helpstring += "--use_tight_points=0/1\n\tUse objectives for being tight on points in collection.\n";
                helpstring += "--use_tight_rays=0/1\n\tUse objectives for being tight on rays in collection.\n";
                helpstring += "--use_unit_vectors=0/1\n\tUse unit vectors in nonbasic space.\n";
                helpstring += "\n# Branch-and-bound options #\n";
                helpstring += "-b 0+ --bb_runs=0+\n\tNumber of branch-and-bound repeats.\n";
                helpstring += "-B strategy --bb_strategy=strategy\n\tBranch-and-bound strategy (see VPCParameters.hpp; default = 536, corresponding to gurobi: 8 + user_cuts: 16 + presolve_off: 512; another common setting is 10776, which in addition enables heuristics_off: 2048, use_best_bound: 8192). Can be set individually. In Cbc, all_cuts_on: 64 adds the cut generators and cut-pass settings of the cbc executable's default run, after the VPCs, and heuristics_on: 4096 adds its default heuristics (those of the Cbc trunk executable with Cbc trunk 6ea8f548 or later, else those of the Cbc 2.10.12 executable); when a number also has all_cuts_off: 32 or heuristics_off: 2048, the off bit wins.\n";
                helpstring += "--cbc=0/1\n";
                helpstring += "--cplex=0/1\n";
                helpstring += "--gurobi=0/1\n";
                helpstring += "--use_best_bound=0/1\n\tGive the B&B solver the best known objective value z (--optfile): cutoff at z + t, bound stop at z - t (Gurobi; Cbc and CPLEX: absolute gap t instead), t = 1e-9 * max(1, |z|), and the --solfile solution as a MIP start (Gurobi, Cbc: *_gurobi.mst/.sol; CPLEX: *_cplex.mst/.sol). A run that ends with no solution under the cutoff is flagged in the CUTOFF_NO_SOL columns.\n";
                helpstring += "--user_cuts=0/1\n";
                helpstring += "--bb_all_cuts=0/1\n\t1: sets bit all_cuts_on (64) of bb_strategy and clears all_cuts_off (32); 0: the reverse. Cbc with all_cuts_on: the cut generators and cut-pass settings of the cbc executable's default run (Cbc trunk 6ea8f548 or later: the trunk executable's; else the Cbc 2.10.12 executable's), after the VPCs. If a bb_strategy number has both bits, all_cuts_off is used.\n";
                helpstring += "--bb_gmics=0/1\n";
                helpstring += "--bb_heuristics=0/1\n\tTurn the B&B solver's primal heuristics off (0: heuristics_off, 2048) or on (1: heuristics_on, 4096).\n";
                helpstring += "--bb_presolve=0/1\n\tTurn the B&B solver's presolve off (0: presolve_off, 512) or on (1: presolve_on, 1024).\n";
                helpstring += "--bb_strong_branching=0/1\n";
                helpstring += "--bb_vpcs_as_rows=0/1\n\tSets bit vpcs_as_rows (32768) of bb_strategy. 0 (default): Cbc gets the VPCs through a CglStored cut generator in one root pass, and Gurobi gets them as user cuts in its callback. 1: the VPCs are added to the model as rows before branch-and-bound (Cbc: applyCuts, as Cbc did before this option; Gurobi: addConstr).\n";
                helpstring += "--bb_mode={0,1,10,11}\n\tWhich branch-and-bound experiments to run (ones = no cuts, tens = vpcs). Branching with GMICs (hundreds digit) is not supported.\n";
                helpstring += "--bb_timelimit=num seconds\n\tNumber of seconds allotted to the solver to run branch-and-bound tests.\n";
                helpstring += "\n# Other options #\n";
                helpstring += "--max_num_hot_start_viol=num viols\n\tMaximum number of violations to allow before hot start is disabled and use solver resolve instead.\n";
                helpstring += "## END OF HELP ##\n";
                std::cout << helpstring << std::endl;
                status = 1;
               }
    } // switch statement for input
  } // process args
  //for (int i = 0; i < argc; i++) {
  //  std::cout << argv[i] << " ";
  //}
  //std::cout << std::endl;
  return status;
} /* processArgs */
