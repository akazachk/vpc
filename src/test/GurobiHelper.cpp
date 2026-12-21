/**
 * @file GurobiHelper.cpp
 * @author A. M. Kazachkov
 * @date 2019-Feb-28
 */
#include "GurobiHelper.hpp"

// Project files
#include "BBHelper.hpp"
#include "CutHelper.hpp" // applyCuts, isCutFinite
#include "DisjunctionUtility.hpp" // createTmpFilename in TMPFOLDER
#include "SolverHelper.hpp"
#include "VPCParameters.hpp"
using namespace VPCParametersNamespace;

#include <chrono>

// COIN-OR
#include <CoinTime.hpp>
#include <OsiCuts.hpp>

// Gurobi
#ifdef USE_GUROBI
#include <gurobi_c++.h>

/**
 * Creates temporary file (in /tmp, or in TMPFOLDER if set) so that it can be read by a different solver
 * It does not delete the file
 */
void createTmpFileCopy(const VPCParameters& params, GRBModel& model, std::string& f_name, const std::string add_ext = ".mps.gz") {
  if (f_name.empty()) {
    try {
      createTmpFilename(f_name, add_ext, params.get(stringParam::TMPFOLDER));
    } catch (const std::exception &e) {
      error_msg(errorstring, "Could not generate temp file: %s.\n", e.what());
      writeErrorToLog(errorstring, params.logfile);
      exit(1);
    }
  } else {
    // Ensure f_name has proper extension
    if (!add_ext.empty() && f_name.compare(f_name.size()-add_ext.size(), add_ext.size(), add_ext) != 0) {
      f_name += add_ext;
    }
  }
  model.write(f_name.c_str());
} /* createTmpFileCopy (Gurobi) */

void setStrategyForBBTestGurobi(const VPCParameters& params, const int strategy,
    GRBModel& model, const double best_bound, int seed = -1) {
  if (seed < 0) seed = params.get(intParam::RANDOM_SEED);
  // Parameters that should always be set
  model.set(GRB_DoubleParam_TimeLimit, params.get(doubleParam::BB_TIMELIMIT)); // time limit
  model.set(GRB_IntParam_Threads, 1); // single-threaded
  if (seed >= 0) {
    model.set(GRB_IntParam_Seed, seed); // random seed
  }
//  model.set(GRB_DoubleParam_MIPGap, param.getEPS()); // I guess the default 1e-4 is okay, though it messes up for large objective values

  if (params.get(VERBOSITY) == 0) {
    model.set(GRB_IntParam_OutputFlag, 0); // turn off output
  } else {
    model.set(GRB_IntParam_OutputFlag, 1); // turn on output
    model.set(GRB_IntParam_DisplayInterval, 1); // set display frequency
  }

  if (strategy <= 0) {
    // Default strategy
  } else {
    if (use_bb_option(strategy, BB_Strategy_Options::user_cuts)) {
      //model.set(GRB_IntParam_DualReductions, 0); // disable dual reductions
      model.set(GRB_IntParam_PreCrush, 1); // must be enabled when using user cuts
    }

    // Turn off all cuts
    if (use_bb_option(strategy, BB_Strategy_Options::all_cuts_off)) {
      model.set(GRB_IntParam_Cuts, 0); // turn off all cuts
    }

    // Presolve
    if (use_bb_option(strategy, BB_Strategy_Options::presolve_off)) {
      model.set(GRB_IntParam_Presolve, 0); // disable presolve
    }

    // Heuristics
    if (use_bb_option(strategy, BB_Strategy_Options::heuristics_off)) {
      model.set(GRB_DoubleParam_Heuristics, 0.); // disable heuristics
      //model.set(GRB_IntParam_PumpPasses, 0); // disable feasibility pump; is this turned off by setting heuristic frequency to 0.?
      //model.set(GRB_IntParam_RINS, 0); // disable RINS; is this turned off by setting heuristic frequency to 0.?
    }

    // Feed the solver the best bound provided
    if (use_bb_option(strategy, BB_Strategy_Options::use_best_bound)) {
      if (!isInfinity(std::abs(best_bound))) {
        // With z = best_bound (in the sense of this model) and t = 1e-9 * max(1, |z|), for a minimization problem:
        // Cutoff: prune subtrees whose objective value is > z + t (no solution worse than the cutoff is reported)
        // BestBdStop: stop when the dual bound is >= z - t
        // Both parameters follow ModelSense, so for a maximization problem the signs flip (Cutoff z - t, BestBdStop z + t)
        // Not set: BestObjStop (stop when the primal bound is <= z)
        const double sense = model.get(GRB_IntAttr_ModelSense); // 1: min, -1: max
        const double tol = bestBoundTolerance(best_bound);
        model.set(GRB_DoubleParam_Cutoff, best_bound + sense * tol);
        model.set(GRB_DoubleParam_BestBdStop, best_bound - sense * tol);
      }
      // Check if user provides mip start or solution file
      std::string solfile = params.get(stringParam::SOLFILE);
      std::string ext1 = "_gurobi.sol.gz";
      std::string ext2 = "_gurobi.sol";
      std::string ext3 = "_gurobi.mst.gz";
      std::string ext4 = "_gurobi.mst";
      bool user_provides_start = false;
      user_provides_start |= (solfile.size() > ext1.size()) && (solfile.compare(solfile.size() - ext1.size(), ext1.size(), ext1) == 0);
      user_provides_start |= (solfile.size() > ext2.size()) && (solfile.compare(solfile.size() - ext2.size(), ext2.size(), ext2) == 0);
      user_provides_start |= (solfile.size() > ext3.size()) && (solfile.compare(solfile.size() - ext3.size(), ext3.size(), ext3) == 0);
      user_provides_start |= (solfile.size() > ext4.size()) && (solfile.compare(solfile.size() - ext4.size(), ext4.size(), ext4) == 0);
      if (user_provides_start) {
        model.read(solfile);
      }
    }
  } /* strategy > 0 */

  // Check if we should use strong branching
  if (use_bb_option(std::abs(strategy), BB_Strategy_Options::strong_branching_on)) {
    model.set(GRB_IntParam_VarBranch, 3); // turn on strong branching
  }
} /* setStrategyForBBTestGurobi */

/**
 * User cut callback
 */
class GurobiUserCutCallback : public GRBCallback {
  public:
    VPCParameters params;
    int num_vars;
    double obj_offset;
    GRBVar* grb_vars;
    const OsiCuts* cuts;
    bool addAsLazy;
    bool setFirstCutPass;
    bool cutsAdded; // whether the cuts were added at the root
    long num_opt_root_passes; // number of root MIPNODE callbacks in which the node relaxation was solved to optimality
    double first_lp_opt;
    BBInfo info; // info.num_cuts_not_added counts the cuts that could not be added as user cuts in the callback
    std::string first_cut_error; // description of the first cut that could not be added as a user cut (empty if none)
    long num_lazy_not_added; // cuts added as user cuts whose lazy copy (addAsLazy) could not be added; not in BBInfo
    std::string first_lazy_error; // description of the first lazy copy that could not be added (empty if none)

    GurobiUserCutCallback(const VPCParameters& params, int num_vars, double obj_offset,
        GRBVar* vars, const OsiCuts* cutsToAdd, const bool lazyFlag = false)
        : params(params), num_vars(num_vars), obj_offset(obj_offset), grb_vars(vars),
        cuts(cutsToAdd), addAsLazy(lazyFlag) {
      this->info.obj = params.get(doubleParam::INF);
      this->first_lp_opt = -1 * params.get(doubleParam::INF);
      this->setFirstCutPass = false;
      this->cutsAdded = false;
      this->num_opt_root_passes = 0;
      this->info.root_passes = 0;
      this->info.first_cut_pass = -1 * params.get(doubleParam::INF);
      this->info.last_cut_pass = -1 * params.get(doubleParam::INF);
      this->info.root_iters = 0;
      this->info.root_time = 0.;
      this->info.last_sol_time = 0.;
      this->info.num_cuts_not_added = 0;
      this->num_lazy_not_added = 0;
//      this->numTimesApplied = 0;
    } /* constructor */

    /**
     * Destructor
     */
    ~GurobiUserCutCallback() {
      if (this->grb_vars) {
        delete[] grb_vars;
      }
    } /* destructor */

  protected:
    double getObjValue() {
      double* vals = GRBCallback::getNodeRel(grb_vars, num_vars);
      double obj_val = obj_offset;
      for (int i = 0; i < num_vars; i++) {
        obj_val += vals[i] * grb_vars[i].get(GRB_DoubleAttr_Obj);
      }
      if (vals) {
        delete[] vals;
      }
      return obj_val;
    } /* getObjValue */

    /**
     * Count one failure in \p count and keep the description of the first one in \p first_error
     */
    static void recordFailure(const int cut_ind, const std::string& description,
        long& count, std::string& first_error) {
      count++;
      if (first_error.empty()) {
        first_error = description + " (cut " + std::to_string(cut_ind) + ")";
      }
    } /* recordFailure */

    /// Code and message of a GRBException, naming the call unless the message already is its name
    static std::string describeException(const GRBException& e, const std::string& call) {
      std::string desc = "code " + std::to_string(e.getErrorCode()) + ", " + e.getMessage();
      if (e.getMessage() != call) {
        desc += " (" + call + ")";
      }
      return desc;
    } /* describeException */

    void callback() {
      try {
        if (where == GRB_CB_MIPSOL) {
          const double obj = GRBCallback::getDoubleInfo(GRB_CB_MIPSOL_OBJ);
          if (obj < this->info.obj) { // integer-feasible solution with better solution has been found
            this->info.last_sol_time = GRBCallback::getDoubleInfo(GRB_CB_RUNTIME);
            this->info.obj = obj;
          }
        }
        else if (where == GRB_CB_MIP) {
          const int num_nodes = GRBCallback::getDoubleInfo(GRB_CB_MIP_NODCNT);
          if (num_nodes > 0) {
            return;
          }
          this->info.root_iters = GRBCallback::getDoubleInfo(GRB_CB_MIP_ITRCNT);
          // Count only root passes in which the relaxation was optimal (see MIPNODE below),
          // since cuts are added at the first such pass
          if (this->num_opt_root_passes == 0) {
            // In case we never enter the root node, keep the first lp opt here
            // This should be updated at the end of presolve?
            // Example in which this is needed: neos-796608_presolved
            const double objValue = GRBCallback::getDoubleInfo(GRB_CB_MIP_OBJBND);
            this->first_lp_opt = objValue;
            this->info.first_cut_pass = objValue;
            this->info.last_cut_pass = objValue;
          }
          else if (this->num_opt_root_passes == 1 && !this->setFirstCutPass) {
            // If we have exactly one round of cuts, the very next MIP cb after the MIPNODE cb
            // should contain the value after that first round of cuts was added
            // However, the MIP cb may be reached several times after the MIPNODE cb
            // (for example, if heuristics are called)
            // For simplicity, we will store the value of the last time the MIP cb is entered with root_passes == 1
            // NB: the obj bound from this call is *rounded* to account for integrality
            const double objValue = GRBCallback::getDoubleInfo(GRB_CB_MIP_OBJBND);
            this->info.first_cut_pass = objValue;
            this->info.last_cut_pass = objValue;
            this->setFirstCutPass = true;

            //const int cutCount = GRBCallback::getIntInfo(GRB_CB_MIP_CUTCNT);
            //printf("### DEBUG: MIP: (pass %ld) Obj value = %f.\n", this->info.root_passes, objValue);
            //printf("### DEBUG: MIP: (pass %ld) Cut count = %d.\n", this->info.root_passes, cutCount);
          }
        }
        else if (where == GRB_CB_MIPNODE) {
          // Note that the MIPNODE callback will be called once for each cut pass during the root node solve.
          // The MIPNODE_NODCNT value will remain at 0 until the root node is complete.
          // If you query relaxation values from during the root node,
          // the first MIPNODE callback will give the relaxation with no cutting planes,
          // and the last will give the relaxation after all root cuts have been applied.
          // ISSUE: if there is exactly one round of cuts, how do we get the relaxation value after that round?
          const int num_nodes = GRBCallback::getDoubleInfo(GRB_CB_MIPNODE_NODCNT);
          if (num_nodes > 0) {
            return;
          }
          this->info.root_passes++;
          //printf("### DEBUG: MIPNODE: Cut pass %ld.\n", this->info.root_passes);
          //printf("### DEBUG: MIPNODE: Obj value = %f.\n", getObjValue());
          this->info.root_time = GRBCallback::getDoubleInfo(GRB_CB_RUNTIME);

          // We cannot query the node relaxation (or add cuts based on it) unless it is optimal.
          // A root MIPNODE callback with a non-optimal status (e.g., the first one) must not
          // count as the pass in which cuts are added; otherwise the cuts would never be added.
          if (GRBCallback::getIntInfo(GRB_CB_MIPNODE_STATUS) != GRB_OPTIMAL) {
            return;
          }
          this->num_opt_root_passes++;

          const double objValue = getObjValue();
          this->info.last_cut_pass = objValue;

#ifdef SAVE_CUT_ROUNDS
          {
            printf("*** INFO: Root pass %03ld: Obj value = %.6f\n", this->num_opt_root_passes, objValue);
            const std::string logname = params.get(stringParam::LOGFILE);
            std::string fileWithCuts = "cutrounds.csv";
            std::string dir, instname, in_file_ext;
            if (!logname.empty()) {
              parseFilename(dir, instname, in_file_ext, logname, params.logfile);
              fileWithCuts = dir + "/" + instname + "_" + fileWithCuts;
            }
            FILE* cutrounds = fopen(fileWithCuts.c_str(), "a");
            if (this->num_opt_root_passes == 1) {
              parseFilename(dir, instname, in_file_ext, params.get(stringParam::FILENAME), params.logfile);
              fprintf(cutrounds, "\n%s,", instname.c_str());
            }
            fprintf(cutrounds, "%.20f,", objValue);
            fclose(cutrounds);
          }
#endif

          // Make sure this is our first entry into the root with an optimal relaxation
          if (this->num_opt_root_passes > 1) {
            if (this->num_opt_root_passes == 2) {
              this->info.first_cut_pass = objValue;
              this->setFirstCutPass = true;
            }
            return;
          }

          this->first_lp_opt = objValue; // root LP relaxation
          this->info.first_cut_pass = objValue; // stores LP relaxation value because we only get here when num_opt_root_passes == 1

          // Add cuts to the model, one at a time
          // A cut that Gurobi rejects as a user cut (GRBException from addCut), or that has a non-finite
          // coefficient or right-hand side (not passed to Gurobi), is counted in info.num_cuts_not_added
          // and skipped; the remaining cuts are still added. A cut added as a user cut whose lazy copy
          // fails (GRBException from addLazy) is counted separately, in num_lazy_not_added.
          // Both counts are reported after optimize().
          if (cuts) {
            for (int cut_ind = 0; cut_ind < cuts->sizeCuts(); cut_ind++) {
              const OsiRowCut* curr_cut = cuts->rowCutPtr(cut_ind);
              const int num_el = curr_cut->row().getNumElements();
              const int* ind = curr_cut->row().getIndices();
              const double* vals = curr_cut->row().getElements();
              const double rhs = curr_cut->rhs();

              std::string reason;
              if (!isCutFinite(num_el, ind, vals, rhs, &reason)) {
                recordFailure(cut_ind, "not passed to Gurobi, " + reason,
                    this->info.num_cuts_not_added, this->first_cut_error);
                continue;
              }

              // Cannot add it all at once due to the C++ interface being worse than the C one
              //GRBaddconstr(model, num_el, ind, vals, GRB_GREATER_EQUAL, rhs, NULL);
              GRBLinExpr lhs = 0;
              for (int i = 0; i < num_el; i++) {
                const int curr_var = ind[i];
                const double curr_value = vals[i];
                lhs += curr_value * grb_vars[curr_var];
              }
              // model.addConstr(lhs, GRB_GREATER_EQUAL, rhs);
              try {
                addCut(lhs, GRB_GREATER_EQUAL, rhs);
              } catch (GRBException& e) {
                recordFailure(cut_ind, describeException(e, "addCut"),
                    this->info.num_cuts_not_added, this->first_cut_error);
                continue; // no lazy copy of a cut that was not added as a user cut
              }
              if (addAsLazy) {
                // Also add as a lazy constraint (requires LazyConstraints = 1, set in doBranchAndBoundWithUserCutsGurobi)
                try {
                  addLazy(lhs, GRB_GREATER_EQUAL, rhs);
                } catch (GRBException& e) {
                  recordFailure(cut_ind, describeException(e, "addLazy"),
                      this->num_lazy_not_added, this->first_lazy_error);
                }
              }
            } /* add cuts to the model */
            this->cutsAdded = true;
          } /* check that cuts is not null */
        } /* where == MIPNODE (make sure we are in the right "where") */
//        else if (where == GRB_CB_MIP) {
//          // Get the number of times cuts were applied
//          num_total_cuts_applied = GRBCallback::getIntInfo(GRB_CB_MIP_CUTCNT);
//        } /* where == MIP (make sure we are in the right "where") */
//        else if (where == GRB_CB_MESSAGE) {
//          // Number user cuts
//          std::string msg = GRBCallback::getStringInfo(GRB_CB_MSG_STRING);
//        } /* where == MESSAGE */
      } catch (GRBException& e) {
        error_msg(errorstring, "Gurobi: Error during callback: %s\n", e.getMessage().c_str());
        writeErrorToLog(errorstring, params.logfile);
        exit(1);
      } catch (...) {
        error_msg(errorstring, "Gurobi: Error during callback.\n");
        writeErrorToLog(errorstring, params.logfile);
        exit(1);
      }
    } /* callback */
}; /* class GurobiUserCutCallback */

void presolveModelWithGurobi(const VPCParameters& params, int strategy, 
    GRBModel& model, double& presolved_lp_opt, std::string& presolved_name,
    const double best_bound) {
//#ifdef TRACE
  printf("\n## Gurobi: Presolving model ##\n");
//#endif
  try {
    GRBModel presolved_model = model.presolve();
    GRBModel presolved_model_mip = presolved_model;
    GRBVar* vars = presolved_model.getVars();
    const int num_vars = presolved_model.get(GRB_IntAttr_NumVars);
    for (int i = 0; i < num_vars; i++) {
      vars[i].set(GRB_CharAttr_VType, GRB_CONTINUOUS);
    }

    strategy = static_cast<int>(BB_Strategy_Options::presolve_on);
    setStrategyForBBTestGurobi(params, strategy, presolved_model, best_bound);

    printf("Solving Gurobi-presolved model to get new LP optimum value.\n");
    presolved_model.optimize();

    // Save optimal value
    int optimstatus = presolved_model.get(GRB_IntAttr_Status);
    if (optimstatus == GRB_OPTIMAL) {
        presolved_lp_opt = presolved_model.get(GRB_DoubleAttr_ObjVal);
        size_t slashindex = presolved_name.find_last_of("/\\");
        presolved_model_mip.set(GRB_StringAttr_ModelName, presolved_name.substr(slashindex+1));
        printf("Saving Gurobi-presolved model to \"%s.mps.gz\".\n", presolved_name.c_str());
        createTmpFileCopy(params, presolved_model_mip, presolved_name, ".mps.gz"); // adds .mps.gz ext
        if (vars) {
          delete[] vars;
        }
    } else {
      error_msg(errorstring, "Gurobi: Was not able to solve presolved model to optimality. Status: %d.\n", optimstatus);
      writeErrorToLog(errorstring, params.logfile);
      exit(1);
    }
  } catch (GRBException& e) {
    error_msg(errorstring, "Gurobi: Exception caught: %s\n", e.getMessage().c_str());
    writeErrorToLog(errorstring, params.logfile);
    exit(1);
  } catch (...) {
    error_msg(errorstring, "Gurobi: Unknown exception caught.\n");
    writeErrorToLog(errorstring, params.logfile);
    exit(1);
  }
} /* presolveModelWithGurobi (GRBModel) */

void presolveModelWithGurobi(const VPCParameters& params, int strategy, const char* f_name,
    double& presolved_lp_opt, std::string& presolved_name, const double best_bound) {
  try {
    GRBEnv env = GRBEnv();
    GRBModel model = GRBModel(env, f_name);
    presolveModelWithGurobi(params, strategy, model, presolved_lp_opt, presolved_name, best_bound);
  } catch (GRBException& e) {
    error_msg(errorstring, "Gurobi: Exception caught: %s\n", e.getMessage().c_str());
    writeErrorToLog(errorstring, params.logfile);
    exit(1);
  } catch (...) {
    error_msg(errorstring, "Gurobi: Unknown exception caught.\n");
    writeErrorToLog(errorstring, params.logfile);
    exit(1);
  }
} /* presolveModelWithGurobi (filename) */

void presolveModelWithGurobi(const VPCParameters& params, int strategy,
    const OsiSolverInterface* const solver, double& presolved_lp_opt,
    std::string& presolved_name, const double best_bound) {
  std::string f_name = "";
  createTmpFileCopy(params, solver, f_name);
  presolveModelWithGurobi(params, strategy, f_name.c_str(), presolved_lp_opt, presolved_name, best_bound);
  remove(f_name.c_str()); // remove temporary file
} /* presolveModelWithGurobi (Osi) */

/** Wall-clock time in seconds since the epoch (for matching a B&B run to a clock log taken on another CPU) */
static double wallClockSeconds() {
  return std::chrono::duration<double>(std::chrono::system_clock::now().time_since_epoch()).count();
} /* wallClockSeconds */

void doBranchAndBoundWithGurobi(const VPCParameters& params, int strategy,
    GRBModel& model, BBInfo& info, const double best_bound, 
    std::vector<double>* const solution = NULL) {
//#ifdef TRACE
  printf("\tRunning B&B with Gurobi. Strategy: %d. Random seed: %d.\n",
      strategy, params.get(intParam::RANDOM_SEED));
//#endif
  try {
    setStrategyForBBTestGurobi(params, strategy, model, best_bound);

    // Wall-clock start and end of the run, printed (and flushed) outside optimize(), so that a log of the CPU's
    // clock speed taken on another CPU can be matched to each run (issue #153)
    printf("\tB&B run wall clock start: %.3f\n", wallClockSeconds());
    fflush(stdout);

    model.optimize();

    int optimstatus = model.get(GRB_IntAttr_Status);

    if (optimstatus == GRB_INF_OR_UNBD) {
      const int presolve_flag = model.get(GRB_IntParam_Presolve);
      if (presolve_flag) {
        model.set(GRB_IntParam_Presolve, 0);
        model.optimize();
        optimstatus = model.get(GRB_IntAttr_Status);
      }
    }

    printf("\tB&B run wall clock end: %.3f\n", wallClockSeconds());
    fflush(stdout);

    // With a cutoff from use_best_bound, "infeasible" (or "infeasible or unbounded") can mean only that
    // no solution is within the cutoff, which happens when the best known objective value is too strong;
    // log it and record the run (see below) instead of exiting
    const double cutoff = model.get(GRB_DoubleParam_Cutoff);
    const bool has_cutoff = !isInfinity(std::abs(cutoff), GRB_INFINITY);
    const bool cutoff_infeasible = has_cutoff
        && (optimstatus == GRB_INFEASIBLE || optimstatus == GRB_INF_OR_UNBD);
    if (!cutoff_infeasible
        && (optimstatus == GRB_INFEASIBLE || optimstatus == GRB_UNBOUNDED || optimstatus == GRB_INF_OR_UNBD)) {
      error_msg(errorstring, "Gurobi: Failed to optimize MIP.\n");
      writeErrorToLog(errorstring, params.logfile);
      exit(1);
    }

    // ObjVal is only available when Gurobi has a feasible solution;
    // reading it otherwise (e.g., time limit reached before any incumbent) throws.
    // In that case, record the objective as infinity (no IP-feasible solution found).
    const bool has_sol = model.get(GRB_IntAttr_SolCount) > 0;
    info.cutoff_no_sol = 0;
    switch (optimstatus) {
      case GRB_INFEASIBLE:
      case GRB_INF_OR_UNBD: {
        // Only reached when cutoff_infeasible: no solution within the cutoff;
        // the dual bound is the cutoff (in the sense of the model)
        info.obj = GRB_INFINITY; // as when a solve stops with no solution (below)
        info.bound = cutoff;
        break;
      }
      case GRB_CUTOFF:
      case GRB_ITERATION_LIMIT:
      case GRB_NODE_LIMIT:
      case GRB_TIME_LIMIT: {
        info.obj = has_sol ? model.get(GRB_DoubleAttr_ObjVal) : GRB_INFINITY;
        if (optimstatus == GRB_CUTOFF) {
          // Status CUTOFF means no solution better than the cutoff was found (ObjBound may not be available):
          // the dual bound is the cutoff
          info.bound = cutoff;
        } else {
          info.bound = model.get(GRB_DoubleAttr_ObjBound);
        }
        if (!has_sol) {
          warning_msg(warnstring,
              "Gurobi: No feasible solution found before stopping (status %d); recording objective as infinity.\n",
              optimstatus);
        }
        break;
      }
      case GRB_USER_OBJ_LIMIT: {
        info.obj = has_sol ? model.get(GRB_DoubleAttr_ObjVal) : GRB_INFINITY;
        info.bound = model.get(GRB_DoubleAttr_ObjBound);
        break;
      }
      case GRB_OPTIMAL: {
        info.obj = model.get(GRB_DoubleAttr_ObjVal);
        info.bound = model.get(GRB_DoubleAttr_ObjBound);
        break;
      }
      default: {
        error_msg(errorstring, "Gurobi: Other status after solve: %d.\n", optimstatus);
        writeErrorToLog(errorstring, params.logfile);
        exit(1);
      }
    } // switch optimistatus
    if (has_cutoff && !has_sol) {
      info.cutoff_no_sol = 1;
      warnCutoffNoSolution("Gurobi", optimstatus, cutoff);
    }
    info.iters = (long) model.get(GRB_DoubleAttr_IterCount);
    info.nodes = (long) model.get(GRB_DoubleAttr_NodeCount);
    info.time = model.get(GRB_DoubleAttr_Runtime);
#if GRB_VERSION_MAJOR > 9 || (GRB_VERSION_MAJOR == 9 && GRB_VERSION_MINOR >= 5)
    info.work = model.get(GRB_DoubleAttr_Work); // like Runtime, for the most recent optimize() call
#endif

#ifdef TRACE
    printf("Gurobi: Solution value: %s.\n", stringValue(info.obj, "%1.6f", GRB_INFINITY).c_str());
    printf("Gurobi: Best bound: %s.\n", stringValue(info.bound, "%1.6f", GRB_INFINITY).c_str());
    printf("Gurobi: Number iterations: %s.\n", stringValue(info.iters, "%ld").c_str());
    printf("Gurobi: Number nodes: %s.\n", stringValue(info.nodes, "%ld").c_str());
    printf("Gurobi: Time: %f.\n", info.time);
#endif

   // Save the solution if needed
   if (solution && model.get(GRB_IntAttr_SolCount) > 0) {
     // Get variables and double-check objective matches
     double obj = model.get(GRB_DoubleAttr_ObjCon);
     GRBVar* vars = model.getVars();
     const int num_vars = model.get(GRB_IntAttr_NumVars);
     (*solution).resize(num_vars);
     for (int i = 0; i < num_vars; i++) {
       (*solution)[i] = vars[i].get(GRB_DoubleAttr_X); // will throw an error if no feasible solution is available
       obj += (*solution)[i] * vars[i].get(GRB_DoubleAttr_Obj);
     }
     if (vars) {
       delete[] vars;
     }
     if (!isVal(obj, info.obj)) {
       error_msg(errorstring, "Gurobi: %.6e, computed objective value from solution, does not match solver's obj value %.6e.\n", obj, info.obj);
       writeErrorToLog(errorstring, params.logfile);
       exit(1);
     }
   } // save ip solution

   if (use_temp_option(params.get(intParam::TEMP), TempOptions::SAVE_IP_OPT) && model.get(GRB_IntAttr_SolCount) > 0) {
     std::string dir, instname, in_file_ext;
     std::string filename = params.get(stringParam::FILENAME);
     parseFilename(dir, instname, in_file_ext, filename, params.logfile);
     std::string f_name = dir + "/" + instname + "_gurobi.mst.gz";
     if (!fexists(f_name.c_str())) {
       printf("Saving Gurobi MIP start file to \"%s\".\n", f_name.c_str());
       model.write(f_name);
     }
   }
  } catch(GRBException& e) {
    error_msg(errorstring, "Gurobi: Exception caught: %s\n", e.getMessage().c_str());
    writeErrorToLog(errorstring, params.logfile);
    exit(1);
  } catch (...) {
    error_msg(errorstring, "Gurobi: Unknown exception caught.\n");
    writeErrorToLog(errorstring, params.logfile);
    exit(1);
  }
} /* doBranchAndBoundWithGurobi (GRBModel) */

void doBranchAndBoundWithUserCutsGurobi(const VPCParameters& params,
    int strategy, GRBModel& model, const OsiCuts* cuts, BBInfo& info,
    const double best_bound, const bool addAsLazy,
    std::vector<double>* const solution = NULL) {
  // Ensure that user cuts setting is enabled
  if (!use_bb_option(strategy, BB_Strategy_Options::user_cuts)) {
    warning_msg(warnstring,
        "Need to use user_cuts option; strategy currently: %d.\n", strategy);
    strategy = enable_bb_option(strategy, BB_Strategy_Options::user_cuts);
  }

  try {
    // With vpcs_as_rows, the cuts are added to the model as rows before optimize(),
    // and the callback adds none (it still collects the root statistics)
    const bool cutsAsRows = use_bb_option(strategy, BB_Strategy_Options::vpcs_as_rows)
        && cuts && cuts->sizeCuts() > 0;

    // Due to using the C++ interface, we need to access the variable list first
    //GRBVar* grb_vars = model.getVars();
    GurobiUserCutCallback cb = GurobiUserCutCallback(params,
        model.get(GRB_IntAttr_NumVars), model.get(GRB_DoubleAttr_ObjCon),
        model.getVars(), cutsAsRows ? NULL : cuts, addAsLazy);
    model.setCallback(&cb);

    if (cutsAsRows) {
      for (int cut_ind = 0; cut_ind < cuts->sizeCuts(); cut_ind++) {
        const OsiRowCut* curr_cut = cuts->rowCutPtr(cut_ind);
        const int num_el = curr_cut->row().getNumElements();
        const int* ind = curr_cut->row().getIndices();
        const double* vals = curr_cut->row().getElements();
        GRBLinExpr lhs = 0;
        for (int i = 0; i < num_el; i++) {
          lhs += vals[i] * cb.grb_vars[ind[i]];
        }
        model.addConstr(lhs, GRB_GREATER_EQUAL, curr_cut->rhs());
      }
      cb.cutsAdded = true; // added as rows
    }

    // Gurobi requires LazyConstraints = 1 before optimize() if the callback calls addLazy
    if (addAsLazy && !cutsAsRows && cuts && cuts->sizeCuts() > 0) {
      model.set(GRB_IntParam_LazyConstraints, 1);
    }

    // Update the model
    model.update();
    /*
    const int retcode = GRBupdatemodel(&model);
    if (retcode) {
      error_msg(errorstring, "Gurobi: Error updating the model; error code: %d.\n", retcode);
      writeErrorToLog(errorstring, params.logfile);
      exit(1);
    }
    */

    // Finally, run B&B
    doBranchAndBoundWithGurobi(params, strategy, model, info, best_bound, solution);

    // Warn if there were cuts to add but the callback never reached a root node with an optimal relaxation
    // (e.g., the instance was solved in presolve or by heuristics before the root LP).
    // In that case this run did not use the cuts.
    if (cuts && cuts->sizeCuts() > 0 && !cb.cutsAdded) {
      warning_msg(warnstring,
          "Gurobi: %d user cuts were not added, because no root node relaxation was solved to optimality in the callback (root passes: %ld).\n",
          cuts->sizeCuts(), cb.info.root_passes);
    }

    // Warn if some cuts could not be added in the callback (they were skipped; the run went on without them).
    // The cuts can be VPCs, or GMICs and VPCs, depending on the caller.
    if (cb.info.num_cuts_not_added > 0) {
      warning_msg(warnstring,
          "Gurobi: %ld of %d cuts could not be added (first error: %s).\n",
          cb.info.num_cuts_not_added, cuts ? cuts->sizeCuts() : 0, cb.first_cut_error.c_str());
    }
    if (cb.num_lazy_not_added > 0) {
      warning_msg(warnstring,
          "Gurobi: %ld of %d cuts were added as user cuts, but their lazy copies could not be added (first error: %s).\n",
          cb.num_lazy_not_added, cuts ? cuts->sizeCuts() : 0, cb.first_lazy_error.c_str());
    }

    // Save information
    info.num_cuts_not_added = cb.info.num_cuts_not_added;
    info.root_passes = cb.info.root_passes;
    if (info.root_passes > 0) {
      info.first_cut_pass = cb.info.first_cut_pass; // second because first is lp opt val
      info.last_cut_pass = cb.info.last_cut_pass;
      info.root_iters = cb.info.root_iters;
      info.root_time = cb.info.root_time;
      info.last_sol_time = cb.info.last_sol_time;
    } else {
      // I guess this can happen if we solve during presolve,
      // or if we do no root passes of cuts
      if (info.nodes == 0) {
        info.first_cut_pass = info.obj;
        info.last_cut_pass = info.obj;
        info.root_iters = info.iters; // all iters were at the root
        info.root_time = info.time; // all time was spent at the root
        info.last_sol_time = cb.info.last_sol_time; // roughly the same as total time in this case
      } else {
        info.first_cut_pass = cb.first_lp_opt;
        info.last_cut_pass = cb.first_lp_opt;
        info.root_iters = cb.info.root_iters;
        info.root_time = cb.info.root_time; // all time was spent at the root
        info.last_sol_time = cb.info.last_sol_time; // roughly the same as total time in this case
      }
    }
//#ifdef TRACE
//    printf("Gurobi: Times cuts applied: %d.\n", cb.numTimesApplied);
//#endif
  } catch (GRBException& e) {
    error_msg(errorstring, "Gurobi: Exception caught: %s\n", e.getMessage().c_str());
    writeErrorToLog(errorstring, params.logfile);
    exit(1);
  } catch (...) {
    error_msg(errorstring, "Gurobi: Unknown exception caught.\n");
    writeErrorToLog(errorstring, params.logfile);
    exit(1);
  }
} /* doBranchAndBoundWithUserCutsGurobi (GRBModel) */

void doBranchAndBoundWithGurobi(const VPCParameters& params, int strategy,
    const char* f_name, BBInfo& info, const double best_bound,
    std::vector<double>* const solution) {
#ifdef TRACE
  printf("\n## Reading from file into Gurobi. ##\n");
#endif
  try {
    GRBEnv env = GRBEnv();
    GRBModel model = GRBModel(env, f_name);
    if (use_bb_option(strategy, BB_Strategy_Options::user_cuts)) {
      doBranchAndBoundWithUserCutsGurobi(params, strategy, model, NULL, info, best_bound, false, solution);
    } else {
      doBranchAndBoundWithGurobi(params, strategy, model, info, best_bound, solution);
    }
  } catch (GRBException& e) {
    error_msg(errorstring, "Gurobi: Exception caught: %s\n", e.getMessage().c_str());
    writeErrorToLog(errorstring, params.logfile);
    exit(1);
  } catch (...) {
    error_msg(errorstring, "Gurobi: Unknown exception caught.\n");
    writeErrorToLog(errorstring, params.logfile);
    exit(1);
  }
} /* doBranchAndBoundWithGurobi (filename) */

void doBranchAndBoundWithGurobi(const VPCParameters& params, int strategy,
    const OsiSolverInterface* const solver, BBInfo& info,
    const double best_bound, std::vector<double>* const solution) {
  std::string f_name;
  createTmpFileCopy(params, solver, f_name);
  doBranchAndBoundWithGurobi(params, strategy, f_name.c_str(), info, best_bound,
      solution);
  remove(f_name.c_str()); // remove temporary file
} /* doBranchAndBoundWithGurobi (Osi) */

void doBranchAndBoundWithUserCutsGurobi(const VPCParameters& params,
    int strategy, const char* f_name, const OsiCuts* cuts, BBInfo& info,
    const double best_bound, const bool addAsLazy) {
#ifdef TRACE
  printf("\n## Reading from file into Gurobi and adding user cuts. ##\n");
#endif
  try {
    GRBEnv env = GRBEnv();
    GRBModel model = GRBModel(env, f_name);
    doBranchAndBoundWithUserCutsGurobi(params, strategy, model, cuts, info, best_bound, addAsLazy);
  } catch (GRBException& e) {
    error_msg(errorstring, "Gurobi: Exception caught: %s\n", e.getMessage().c_str());
    writeErrorToLog(errorstring, params.logfile);
    exit(1);
  } catch (...) {
    error_msg(errorstring, "Gurobi: Unknown exception caught.\n");
    writeErrorToLog(errorstring, params.logfile);
    exit(1);
  }
} /* doBranchAndBoundWithUserCutsGurobi (filename) */

void doBranchAndBoundWithUserCutsGurobi(const VPCParameters& params, int strategy,
    const OsiSolverInterface* const solver, const OsiCuts* cuts, BBInfo& info,
    const double best_bound, const bool addAsLazy) {
  std::string f_name;
  createTmpFileCopy(params, solver, f_name);
  doBranchAndBoundWithUserCutsGurobi(params, strategy, f_name.c_str(), cuts, info, best_bound, addAsLazy);
  remove(f_name.c_str()); // remove temporary file
} /* doBranchAndBoundWithUserCutsGurobi (Osi) */
#endif /* USE_GUROBI */
