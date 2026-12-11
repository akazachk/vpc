/**
 * @file CbcHelper.cpp
 * @author A. M. Kazachkov
 * @date 2021-Oct-3
 */
#include "CbcHelper.hpp"

// Project files
#include "BBHelper.hpp"
#include "CutHelper.hpp" // applyCuts
#include "SolverHelper.hpp"
#include "VPCParameters.hpp"
using namespace VPCParametersNamespace;

// COIN-OR
#include <CoinTime.hpp>
#include <OsiCuts.hpp>

#ifdef USE_CBC
#include <CbcModel.hpp>

// Variable selection
#include <CbcBranchDefaultDecision.hpp>
#include <OsiChooseVariable.hpp>

// General strategy
#include <CbcStrategy.hpp>

// MIP start (use_best_bound)
#include <CoinFileIO.hpp>
#include <OsiClpSolverInterface.hpp>
#include <sstream>
#include <unordered_map>
#endif // USE_CBC

#ifdef USE_CBC
/**
 * @brief Reads a MIP start for \p cbc_model from a solution file with lines "name value"
 * (a Gurobi .mst or .sol file, possibly gzipped; lines starting with # are comments),
 * matching variables by name; returns false if the file or the model's column names cannot be read
 *
 * Variables of the model that the file does not list are set to 0 (and counted in \p num_missing);
 * names in the file that the model does not have are skipped (and counted in \p num_unknown)
 */
bool readMIPStartCbc(const std::string& filename, CbcModel* const cbc_model,
    std::vector<double>& start, int& num_missing, int& num_unknown) {
  num_missing = 0;
  num_unknown = 0;
  const OsiClpSolverInterface* const clp_solver = dynamic_cast<const OsiClpSolverInterface*>(cbc_model->solver());
  if (!clp_solver || clp_solver->getModelPtr()->lengthNames() == 0) {
    return false; // no column names to match
  }
  const ClpModel* const clp_model = clp_solver->getModelPtr();
  const int num_cols = cbc_model->solver()->getNumCols();
  std::unordered_map<std::string, int> col_index;
  col_index.reserve(num_cols);
  for (int col = 0; col < num_cols; col++) {
    col_index.emplace(clp_model->getColumnName(col), col);
  }
  if (static_cast<int>(col_index.size()) != num_cols) {
    return false; // repeated names: cannot match by name
  }

  CoinFileInput* input = NULL;
  try {
    input = CoinFileInput::create(filename); // handles .gz
  } catch (...) {
    if (input) { delete input; }
    return false;
  }
  if (!input) {
    return false;
  }

  start.assign(num_cols, 0.);
  std::vector<bool> listed(num_cols, false);
  char buffer[4096];
  std::string line;
  bool at_end = false;
  while (!at_end) {
    if (input->gets(buffer, sizeof(buffer))) {
      line += buffer;
      if (line.empty() || line.back() != '\n') {
        continue; // the line continues in the next buffer
      }
    } else {
      at_end = true; // parse a last line with no newline at the end
      if (line.empty()) {
        break;
      }
    }
    std::istringstream iss(line);
    line.clear();
    std::string name;
    double value;
    if (!(iss >> name) || name[0] == '#') {
      continue; // empty line or comment
    }
    if (!(iss >> value)) {
      continue; // no value on this line
    }
    const auto it = col_index.find(name);
    if (it == col_index.end()) {
      num_unknown++;
      continue;
    }
    start[it->second] = value;
    listed[it->second] = true;
  }
  delete input;
  for (int col = 0; col < num_cols; col++) {
    if (!listed[col]) {
      num_missing++;
    }
  }
  return num_missing < num_cols;
} /* readMIPStartCbc */

/// @brief true if \p strategy asks for use_best_bound and \p best_bound is finite, so the B&B run gets a cutoff
bool useBestBoundCutoffCbc(const int strategy, const double best_bound) {
  return strategy > 0
      && use_bb_option(strategy, BB_Strategy_Options::use_best_bound)
      && !isInfinity(std::abs(best_bound));
} /* useBestBoundCutoffCbc */

void setStrategyForBBTestCbc(
    const VPCParametersNamespace::VPCParameters& params,
    const int given_strategy,
    CbcModel* const cbc_model,
    const double best_bound,
    int seed = -1) {
  if (seed < 0) seed = params.get(intParam::RANDOM_SEED);
  // Parameters that should always be set
  cbc_model->setMaximumSeconds(params.get(doubleParam::BB_TIMELIMIT)); // time limit
  cbc_model->setRandomSeed(seed); // random seed

  int strategy = given_strategy;
  if (strategy <= 0) {
    // Default strategy
    CbcStrategyDefault strategy;
    cbc_model->setStrategy(strategy);
    /*
    CbcStrategyDefault strategy(-1);
    strategy.setupPreProcessing(-1,0);
    cbc_model->setStrategy(strategy);
    cbc_model->setMaximumCutPassesAtRoot(0);
    cbc_model->setMaximumCutPasses(0);
    cbc_model->setWhenCuts(0);
    */
  } else {
    if (use_bb_option(strategy, BB_Strategy_Options::user_cuts)) {
      // Make sure dual reductions are off
    }

    // Turn off all cuts
    if (use_bb_option(strategy, BB_Strategy_Options::all_cuts_off)) {
      cbc_model->setMaximumCutPassesAtRoot(0);
      cbc_model->setMaximumCutPasses(0);
      cbc_model->setWhenCuts(0);
    }

    // Presolve
    if (use_bb_option(strategy, BB_Strategy_Options::presolve_off)) {
      cbc_model->setTypePresolve(0);
    }

    // Feed the solver the best bound provided
    if (use_bb_option(strategy, BB_Strategy_Options::use_best_bound)) {
      if (useBestBoundCutoffCbc(strategy, best_bound)) {
        // With z = best_bound and t = 1e-9 * max(1, |z|): cutoff at z + t for a minimization problem.
        // Cbc keeps the cutoff as minimization, and z is in the sense of the instance file
        // (vpc may have negated the objective to make the problem a minimization), so the cutoff is file_sense * z + t
        // (for a maximization file, the cutoff -(z - t)).
        // Cbc has no parameter to stop when the dual bound reaches z - t;
        // instead the absolute gap at which it stops is raised to t, if it is smaller than t
        // (vpc sets CbcAllowableGap to 1e-10 in setIPSolverParameters)
        const double tol = bestBoundTolerance(best_bound);
        cbc_model->setCutoff(params.file_obj_sense * best_bound + tol);
        cbc_model->setAllowableGap(CoinMax(cbc_model->getAllowableGap(), tol));
      }

      // Check if user provides a MIP start (the Gurobi files that setStrategyForBBTestGurobi reads)
      const std::string solfile = params.get(stringParam::SOLFILE);
      const std::vector<std::string> exts = { "_gurobi.sol.gz", "_gurobi.sol", "_gurobi.mst.gz", "_gurobi.mst" };
      bool user_provides_start = false;
      for (const std::string& ext : exts) {
        user_provides_start |= (solfile.size() > ext.size()) && (solfile.compare(solfile.size() - ext.size(), ext.size(), ext) == 0);
      }
      if (user_provides_start) {
        std::vector<double> start;
        int num_missing = 0, num_unknown = 0;
        if (!readMIPStartCbc(solfile, cbc_model, start, num_missing, num_unknown)) {
          warning_msg(warnstring,
              "Cbc: Could not read a MIP start from %s (file not readable, the model has no unique column names, or no name in the file matches the model); running without it.\n",
              solfile.c_str());
        } else {
          if (num_missing > 0 || num_unknown > 0) {
            warning_msg(warnstring,
                "Cbc: MIP start %s: %d variables not listed (set to 0), %d names not in the model.\n",
                solfile.c_str(), num_missing, num_unknown);
          }
          // setBestSolution with check = true fixes the integer variables, solves the LP,
          // and keeps the start only if that LP is feasible (with the objective value it computes).
          // First check it on a copy of the model without the cutoff, so a start that is feasible
          // but beyond the cutoff (best known objective value too strong) is reported as such
          CbcModel check_model(*(cbc_model->solver()));
          check_model.setCutoff(COIN_DBL_MAX); // no cutoff (Cbc keeps the cutoff as minimization)
          check_model.messageHandler()->setLogLevel(0);
          check_model.setBestSolution(start.data(), static_cast<int>(start.size()), COIN_DBL_MAX, true);
          if (!check_model.bestSolution()) {
            warning_msg(warnstring,
                "Cbc: MIP start from %s is not feasible for this model; running without it.\n",
                solfile.c_str());
          } else {
            const double start_obj = check_model.getObjValue();
            const double sense = cbc_model->solver()->getObjSense();
            // Compare as minimization: Cbc's value sense * start_obj with the cutoff file_sense * z + t
            const bool beyond_cutoff = useBestBoundCutoffCbc(strategy, best_bound)
                && sense * start_obj > params.file_obj_sense * best_bound + bestBoundTolerance(best_bound);
            if (beyond_cutoff) {
              warning_msg(warnstring,
                  "Cbc: MIP start from %s has objective value %.17g, beyond the cutoff from use_best_bound (best known objective value %.17g); running without it.\n",
                  solfile.c_str(), params.file_obj_sense * sense * start_obj, best_bound); // both in the file's sense
            } else {
              cbc_model->setBestSolution(start.data(), static_cast<int>(start.size()), COIN_DBL_MAX, true);
              if (cbc_model->bestSolution()) {
                printf("Cbc: MIP start from %s accepted, objective value %.17g.\n",
                    solfile.c_str(), cbc_model->getObjValue());
              } else {
                warning_msg(warnstring,
                    "Cbc: MIP start from %s (objective value %.17g) was not accepted; running without it.\n",
                    solfile.c_str(), start_obj);
              }
            }
          }
        }
      } // user_provides_start
    } // use_best_bound
  }

  // Check if we should use strong branching
  // Not sure this works when using StrategyDefault as well...
  if (use_bb_option(std::abs(strategy), BB_Strategy_Options::strong_branching_on)) {
    CbcBranchDefaultDecision branch;
    OsiChooseStrong choose;
    choose.setNumberStrong(cbc_model->solver()->getNumCols());
    choose.setNumberBeforeTrusted(std::numeric_limits<int>::max());
    branch.setChooseMethod(choose);
    cbc_model->setBranchingMethod(branch);
  }
} /* setStrategyForBBTestCbc */

/// @brief This is so user can trap events and capture useful statistics
/// CbcModel model_ is available as well as anything else you care to pass in.
class CbcUserCutEventHandler : public CbcEventHandler {
  public:
    VPCParameters params;
    int num_vars;
    double obj_offset;
    const OsiCuts* cuts;
    bool addAsLazy;
    double first_lp_opt;
    BBInfo info;

    /**@name Overrides */
    //@{
    /// @brief Custom event handler that keeps history of the tree
    /// @details Returns CbcAction based on one of the following events
    ///   enum CbcEvent {
    ///     *! Processing of the current node is complete. amk: Called within CbcModel::doOneNode.
    ///     node = 200,
    ///     *! A tree status interval has arrived.
    ///     *! amk: Called within CbcModel::branchAndBound.
    ///     *! amk: At this point, we know the next step will be picking the next leaf node to branch on using tree_->bestNode(cutoff);
    ///     *! amk: We may not reach a treeStatus interval if stoppingCriterionReached() is true after doOneNode is called (below the treeStatus event).
    ///     *! amk: If stoppingCriterionReached(), the tree is destroyed in tree_->cleanTree().
    ///     treeStatus,
    ///     *! A solution has been found.
    ///     solution,
    ///     *! A heuristic solution has been found.
    ///     heuristicSolution,
    ///     *! A solution will be found unless user takes action (first check).
    ///     beforeSolution1,
    ///     *! A solution will be found unless user takes action (thorough check).
    ///     beforeSolution2,
    ///     *! After failed heuristic.
    ///     afterHeuristic,
    ///     *! On entry to small branch and bound.
    ///     smallBranchAndBound,
    ///     *! After a pass of heuristic.
    ///     heuristicPass,
    ///     *! When converting constraints to cuts.
    ///     convertToCuts,
    ///     *! Having generated cuts, allows user to think. // amk: added in Cbc 2.10
    ///     generatedCuts,
    ///     *! End of search.
    ///     endSearch
    ///   };
    virtual CbcAction event(CbcEvent whichEvent) {
      const int num_nodes = model_->getNodeCount();
      const double objValue = model_->getBestPossibleObjValue(); //model_->solver()->getObjValue();
      this->info.bound = objValue;
      if (num_nodes == 0) {
        if (this->info.root_passes == 1) {
          this->info.first_cut_pass = objValue;
        }
      }

      { /// DEBUG DEBUG
        if (model_->currentNumberCuts() > 0 || model_->globalCuts()->sizeRowCuts() > 0) {
          exit(1);
        }
      } /// DEBUG DEBUG

      if (whichEvent == CbcEventHandler::treeStatus) {
      }
      else if (whichEvent == CbcEventHandler::node) {
        if (num_nodes <= 1) {
          this->info.root_iters = model_->getIterationCount();
          if (this->info.root_passes == 0) {
            // In case no cuts are ever generated
            this->info.first_cut_pass = objValue;
            this->info.last_cut_pass = objValue;
          }
        }
      }
      else if (whichEvent == CbcEventHandler::beforeSolution2) {
        this->info.last_sol_time = model_->getCurrentSeconds();
      }
#ifdef CBC_VERSION_210PLUS
      else if (whichEvent == CbcEventHandler::generatedCuts) {
        if (num_nodes == 0) {
          // When root_passes = 0, we have not applied any cuts yet
          this->info.root_passes++;
          this->info.last_cut_pass = objValue;
        }
      }
#endif // CBC_VERSION_210PLUS
      return CbcEventHandler::CbcAction::noAction;
    } /* event */
    //@}

    /**@name Constructors, destructor, etc. */
    //@{
    /// @brief Default constructor
    CbcUserCutEventHandler() {
      initialize(NULL);
    } /* constructor (default) */

    /// @brief Special constructors
    CbcUserCutEventHandler(
        const VPCParameters& params,
        int num_vars,
        double obj_offset,
        const OsiCuts* cutsToAdd,
        const bool lazyFlag = false
        ) : params(params), num_vars(num_vars), obj_offset(obj_offset), cuts(cutsToAdd), addAsLazy(lazyFlag) {
    } /* constructor (custom) */

    /// @brief Constructor with pointer to model (redundant as setEventHandler does)
    CbcUserCutEventHandler(CbcModel* model) : CbcEventHandler(model) {
      try {
        initialize(dynamic_cast<CbcUserCutEventHandler*>(model->getEventHandler()));
      } catch (std::exception& e) {
        initialize(NULL);
      }
    } /* constructor (pointer to CbcModel) */

    /// @brief Destructor
    virtual ~CbcUserCutEventHandler() {
    } /* destructor */

    /// @brief The copy constructor
    CbcUserCutEventHandler(const CbcUserCutEventHandler& rhs) : CbcEventHandler(rhs) {
      initialize(&rhs);
    } /* copy constructor */

    /// @brief Assignment
    CbcUserCutEventHandler& operator=(const CbcUserCutEventHandler& rhs) {
      if (this != &rhs) {
        CbcEventHandler::operator=(rhs);
      }
      initialize(&rhs);
      return *this;
    } /* assignment operator */

    /// @brief Clone
    virtual CbcEventHandler* clone() const {
      return new CbcUserCutEventHandler(*this);
    } /* clone */
    //@}

  protected:
    ///@{
    /// @name Helper methods

    /// @brief Copy our stuff
    void initialize(const CbcUserCutEventHandler* const rhs) {
      if (rhs) {
        this->params = rhs->params;
        this->num_vars = rhs->num_vars;
        this->obj_offset = rhs->obj_offset;
        this->cuts = rhs->cuts;
        this->addAsLazy = rhs->addAsLazy;
        this->first_lp_opt = rhs->first_lp_opt;
        this->info = rhs->info;
      } else {
        this->num_vars = -1;
        this->obj_offset = 0.;
        this->addAsLazy = false;
        this->info.obj = params.get(doubleParam::INF);
        this->first_lp_opt = -1 * params.get(doubleParam::INF);
        this->info.root_passes = 0;
        this->info.first_cut_pass = -1 * params.get(doubleParam::INF);
        this->info.last_cut_pass = -1 * params.get(doubleParam::INF);
        this->info.root_iters = 0;
        this->info.root_time = 0.;
        this->info.last_sol_time = 0.;
      }
    } /* initialize */
    //@}
}; /* CbcUserCutEventHandler */

void doBranchAndBoundWithCbc(
    const VPCParameters& params,
    int strategy,
    CbcModel& model,
    BBInfo& info,
    const double best_bound,
    std::vector<double>* const solution = NULL) {
  printf("\tRunning B&B with Cbc. Strategy: %d. Random seed: %d.\n",
      strategy, params.get(intParam::RANDOM_SEED));
  setStrategyForBBTestCbc(params, strategy, &model, best_bound);

  // Cutoff from use_best_bound (setStrategyForBBTestCbc sets it as minimization: file_sense * z + t),
  // in the sense and units of the model's objective values, as info.obj and info.bound report them
  const bool has_cutoff = useBestBoundCutoffCbc(strategy, best_bound);
  const double sense = model.solver()->getObjSense();
  const double cutoff = has_cutoff ? sense * (params.file_obj_sense * best_bound + bestBoundTolerance(best_bound)) : 0.;

  model.branchAndBound(params.get(intParam::VERBOSITY) > 0 ? 3 : 0);

  // Status of problem - 0 finished, 1 stopped, 2 difficulties
  // With a cutoff from use_best_bound, "proven infeasible" can mean only that no solution is within the cutoff,
  // which happens when the best known objective value is too strong; log it and record the run instead of exiting
  const int optimstatus = model.status();
  const bool has_sol = model.bestSolution() != NULL;
  const bool cutoff_infeasible = has_cutoff && !has_sol && model.isProvenInfeasible();
  if (!cutoff_infeasible && (optimstatus == 0 || optimstatus == 1 || optimstatus == 2) &&
      (model.isProvenInfeasible() || model.isContinuousUnbounded() || model.isProvenDualInfeasible())) {
    error_msg(errorstring, "Cbc: Failed to optimize MIP.\n");
    writeErrorToLog(errorstring, params.logfile);
    exit(1);
  }

  // Collect statistics
  info.time = CoinCpuTime()
    - model.getDblParam(CbcModel::CbcStartSeconds);
  info.obj = model.getObjValue();
  info.bound = cutoff_infeasible ? cutoff : model.getBestPossibleObjValue();
  info.cutoff_no_sol = 0;
  if (has_cutoff && !has_sol) {
    info.cutoff_no_sol = 1;
    warnCutoffNoSolution("Cbc", optimstatus, cutoff);
  }
  info.iters = model.getIterationCount();
  info.nodes = model.getNodeCount();
  //info.last_cut_pass = model.rootObjectiveAfterCuts();

#ifdef TRACE
    printf("Cbc: Solution value: %s.\n", stringValue(info.obj, "%1.6f", params.get(doubleParam::INF)).c_str());
    printf("Cbc: Best bound: %s.\n", stringValue(info.bound, "%1.6f", params.get(doubleParam::INF)).c_str());
    printf("Cbc: Number iterations: %s.\n", stringValue(info.iters, "%ld").c_str());
    printf("Cbc: Number nodes: %s.\n", stringValue(info.nodes, "%ld").c_str());
    printf("Cbc: Time: %f.\n", info.time);
#endif
} /* doBranchAndBoundWithCbc (CbcModel) */

void doBranchAndBoundWithUserCutsCbc(
    const VPCParameters& params,
    int strategy,
    CbcModel& model,
    const OsiCuts* cuts,
    BBInfo& info,
    const double best_bound,
    const bool addAsLazy,
    std::vector<double>* const solution = NULL) {
  // Ensure that user cuts setting is enabled
  if (!use_bb_option(strategy, BB_Strategy_Options::user_cuts)) {
    warning_msg(warnstring,
        "Need to use user_cuts option; strategy currently: %d.\n", strategy);
    strategy = enable_bb_option(strategy, BB_Strategy_Options::user_cuts);
  }

  // Add custom event handler
  double objOffset = 0.;
  model.solver()->getDblParam(OsiDblParam::OsiObjOffset, objOffset);
  CbcUserCutEventHandler* cb = new CbcUserCutEventHandler(params,
      model.getNumCols(), objOffset, cuts, addAsLazy);

  // Apply cuts
  if (cuts) {
    model.solver()->applyCuts(*cuts);
    //applyCutsCustom(model.solver(), *cuts);
  }

  if (!cb) {
    error_msg(errstr, "Could not get event handler.\n");
    writeErrorToLog(errstr, params.logfile);
    exit(1);
  }

  // CbcModel makes clone of event handler
  model.passInEventHandler(cb);
  delete cb;
  cb = NULL;

  // Finally, run B&B
  doBranchAndBoundWithCbc(params, strategy, model, info, best_bound, solution);

  // Get back eventHandler
  try {
    cb = dynamic_cast<CbcUserCutEventHandler*>(model.getEventHandler());
  } catch (std::exception& e) {
  }
  if (!cb) {
    error_msg(errstr, "Could not get event handler.\n");
    writeErrorToLog(errstr, params.logfile);
    exit(1);
  }

  // Save information
  info.root_passes = cb->info.root_passes;
  if (info.root_passes > 0) {
    info.first_cut_pass = cb->info.first_cut_pass; // second because first is lp opt val
    info.last_cut_pass = cb->info.last_cut_pass;
    //info.last_cut_pass = model.rootObjectiveAfterCuts();
    info.root_iters = cb->info.root_iters;
    info.root_time = cb->info.root_time;
    info.last_sol_time = cb->info.last_sol_time;
  } else {
    // I guess this can happen if we solve during presolve,
    // or if we do no root passes of cuts
    if (info.nodes == 0) {
      info.first_cut_pass = info.obj;
      info.last_cut_pass = info.obj;
      info.root_iters = info.iters; // all iters were at the root
      info.root_time = info.time; // all time was spent at the root
      info.last_sol_time = cb->info.last_sol_time; // roughly the same as total time in this case
    } else {
      info.first_cut_pass = cb->first_lp_opt;
      info.last_cut_pass = cb->first_lp_opt;
      info.root_iters = cb->info.root_iters;
      info.root_time = cb->info.root_time; // all time was spent at the root
      info.last_sol_time = cb->info.last_sol_time; // roughly the same as total time in this case
    }
  }
} /* doBranchAndBoundWithUserCutsCbc (CbcModel) */

void doBranchAndBoundWithCbc(const VPCParameters& params, int strategy,
    const char* f_name, BBInfo& info, const double best_bound,
    std::vector<double>* const solution) {
#ifdef TRACE
  printf("\n## Reading from file into Cbc. ##\n");
#endif
  // Read in file
  OsiSolverInterface* BBSolver;
  initializeSolver(BBSolver, params.get(FILENAME), params.get(VERBOSITY), params.get(TIMELIMIT), params.logfile);

  // Set up model
  CbcModel* cbc_model = new CbcModel;
  cbc_model->swapSolver(BBSolver);
  cbc_model->setModelOwnsSolver(true);
  setIPSolverParameters(cbc_model, params.get(VERBOSITY));

  if (use_bb_option(strategy, BB_Strategy_Options::user_cuts)) {
    doBranchAndBoundWithUserCutsCbc(params, strategy, *cbc_model, NULL, info, best_bound, false, solution);
  } else {
    doBranchAndBoundWithCbc(params, strategy, *cbc_model, info, best_bound, solution);
  }

  if (BBSolver && !cbc_model->modelOwnsSolver()) { delete BBSolver; }
  if (cbc_model) { delete cbc_model; }
} /* doBranchAndBoundWithCbc (filename) */

void doBranchAndBoundWithCbc(const VPCParameters& params, int strategy,
    const OsiSolverInterface* const solver, BBInfo& info,
    const double best_bound, std::vector<double>* const solution) {
  //std::string f_name;
  //createTmpFileCopy(params, solver, f_name);
  //doBranchAndBoundWithCbc(params, strategy, f_name.c_str(), info, best_bound, solution);
  //remove(f_name.c_str()); // remove temporary file

  OsiSolverInterface* BBSolver = solver->clone();
  setLPSolverParameters(BBSolver, params.get(VERBOSITY), params.get(TIMELIMIT));

  // Set up model
  CbcModel* cbc_model = new CbcModel;
  cbc_model->swapSolver(BBSolver);
  cbc_model->setModelOwnsSolver(true);
  setIPSolverParameters(cbc_model, params.get(VERBOSITY));

  if (use_bb_option(strategy, BB_Strategy_Options::user_cuts)) {
    doBranchAndBoundWithUserCutsCbc(params, strategy, *cbc_model, NULL, info, best_bound, false, solution);
  } else {
    doBranchAndBoundWithCbc(params, strategy, *cbc_model, info, best_bound, solution);
  }

  if (BBSolver && !cbc_model->modelOwnsSolver()) { delete BBSolver; }
  if (cbc_model) { delete cbc_model; }
} /* doBranchAndBoundWithCbc (Osi) */

void doBranchAndBoundWithUserCutsCbc(const VPCParameters& params,
    int strategy, const char* f_name, const OsiCuts* cuts, BBInfo& info,
    const double best_bound, const bool addAsLazy) {
#ifdef TRACE
  printf("\n## Reading from file into Cbc and adding user cuts. ##\n");
#endif
  // Read in file
  OsiSolverInterface* BBSolver;
  initializeSolver(BBSolver, params.get(FILENAME), params.get(VERBOSITY), params.get(TIMELIMIT), params.logfile);

  // Set up model
  CbcModel* cbc_model = new CbcModel;
  cbc_model->swapSolver(BBSolver);
  cbc_model->setModelOwnsSolver(true);
  setIPSolverParameters(cbc_model, params.get(VERBOSITY));

  doBranchAndBoundWithUserCutsCbc(params, strategy, *cbc_model, cuts, info, best_bound, addAsLazy);

  if (BBSolver && !cbc_model->modelOwnsSolver()) { delete BBSolver; }
  if (cbc_model) { delete cbc_model; }
} /* doBranchAndBoundWithUserCutsCbc (filename) */

void doBranchAndBoundWithUserCutsCbc(const VPCParameters& params, int strategy,
    const OsiSolverInterface* const solver, const OsiCuts* cuts, BBInfo& info,
    const double best_bound, const bool addAsLazy) {
  //std::string f_name;
  //createTmpFileCopy(params, solver, f_name);
  //doBranchAndBoundWithUserCutsCbc(params, strategy, f_name.c_str(), cuts, info, best_bound, addAsLazy);
  //remove(f_name.c_str()); // remove temporary file

  OsiSolverInterface* BBSolver = solver->clone();
  setLPSolverParameters(BBSolver, params.get(VERBOSITY), params.get(TIMELIMIT));

  // Set up model
  CbcModel* cbc_model = new CbcModel;
  cbc_model->swapSolver(BBSolver);
  cbc_model->setModelOwnsSolver(true);
  setIPSolverParameters(cbc_model, params.get(VERBOSITY));

  doBranchAndBoundWithUserCutsCbc(params, strategy, *cbc_model, cuts, info, best_bound, addAsLazy);

  if (BBSolver && !cbc_model->modelOwnsSolver()) { delete BBSolver; }
  if (cbc_model) { delete cbc_model; }
} /* doBranchAndBoundWithUserCutsCbc (Osi) */

///**
// * Perform branch-and-bound without cuts
// */
//void doBranchAndBoundNoCuts(const VPCParametersNamespace::VPCParameters& params,
//    const OsiSolverInterface* const solver, BBInfo& info) {
//#ifdef TRACE
//  printf("\nBB with no cuts.\n");
//#endif
//  const bool test_using_main = false;
//
//  // Set up solver
//  SolverInterface* BBSolver;
//  BBSolver = dynamic_cast<SolverInterface*>(solver->clone());
//  setLPSolverParameters(BBSolver, params.get(intParam::VERBOSITY), params.get(doubleParam::TIMELIMIT));
//
//  // Set up model
//  CbcModel* cbc_model = new CbcModel;
//  cbc_model->swapSolver(BBSolver);
//  cbc_model->setModelOwnsSolver(true);
//  setIPSolverParameters(cbc_model, params.get(VERBOSITY));
//
//  // Set up options and run B&B
//  if (!test_using_main) {
//    setStrategyForBBTestCbc(params, cbc_model);
//#ifdef TRACE
//    cbc_model->branchAndBound(3);
//#else
//    cbc_model->branchAndBound(0);
//#endif
//  } else {
//#ifndef CBC_VERSION_210PLUS
//    CbcMain0(*cbc_model);
//    std::string name, logLevel, presolveOnOff, preprocessOnOff, cutsOnOff, heurOnOff, solveOption;
//    name = "BBHelper_doBranchAndBoundNoCuts";
//    presolveOnOff = "-presolve=off";
//    preprocessOnOff = "-preprocess=off";
//    cutsOnOff = "-cuts=off";
//    heurOnOff = "-heur=off";
//    solveOption = "-solve";
//#ifdef TRACE
//    logLevel = "-loglevel=3";
//#else
//    logLevel = "-loglevel=0";
//#endif
//
//    int argc = 0;
//    const char** cbc_options = new const char*[20];
//    cbc_options[argc++] = name.c_str();
//    cbc_options[argc++] = logLevel.c_str();
//    cbc_options[argc++] = presolveOnOff.c_str();
//    cbc_options[argc++] = preprocessOnOff.c_str();
//    cbc_options[argc++] = cutsOnOff.c_str();
//    cbc_options[argc++] = heurOnOff.c_str();
//    cbc_options[argc++] = solveOption.c_str();
//
//    CbcMain1(argc, cbc_options, *cbc_model);
//    delete[] cbc_options;
//#endif
//  }
//
//  // Collect statistics
//  info.time = CoinCpuTime()
//    - cbc_model->getDblParam(CbcModel::CbcStartSeconds);
//  info.obj = cbc_model->getObjValue();
//  info.iters = cbc_model->getIterationCount();
//  info.nodes = cbc_model->getNodeCount();
//  //info.bound = cbc_model->getCutoff();
//  //info.bound = cbc_model->getDblParam(CbcModel::CbcDblParam::CbcCurrentCutoff);
//
//  // Free
//  if (cbc_model) {
//    delete cbc_model;
//    cbc_model = NULL;
//  }
//} /* doBranchAndBoundNoCuts */
//
///**
// * Perform branch-and-bound using the given cuts, perhaps doing cut selection
// */
//void doBranchAndBoundYesCuts(const VPCParametersNamespace::VPCParameters& params,
//    const OsiSolverInterface* const solver, BBInfo& info, const OsiCuts& structCuts,
//    const bool doCutSelection, const int numCutsToAddPerRound,
//    const int maxRounds, const std::string logstring) {
//  //#ifdef TRACE
//  printf("%s", logstring.c_str());
//  //#endif
//  const bool test_using_main = false;
//
//  // Check that there are cuts
//  const int numCuts = structCuts.sizeCuts();
//  if (numCuts == 0) {
//    info.nodes = 0;
//    info.time = 0.;
//    return;
//  }
//
//  // Set up solver
//  SolverInterface* BBSolver;
//  BBSolver = dynamic_cast<SolverInterface*>(solver->clone());
//  setLPSolverParameters(BBSolver, params.get(intParam::VERBOSITY), params.get(doubleParam::TIMELIMIT));
//
//  // Apply cuts
//  //  if (doCutSelection) {
//  //    applyCutsInRounds(BBSolver, structCuts, numCutsToAddPerRound, maxRounds);
//  //  } else {
//  applyCutsCustom(BBSolver, structCuts, params.logfile);
//  //  }
//
//  // Set up model
//  CbcModel* cbc_model = new CbcModel;
//  cbc_model->swapSolver(BBSolver);
//  cbc_model->setModelOwnsSolver(true);
//  setIPSolverParameters(cbc_model, params.get(VERBOSITY));
//
//  // Set up options and run B&B
//  if (!test_using_main) {
//    setStrategyForBBTestCbc(params, cbc_model);
//#ifdef TRACE
//    cbc_model->branchAndBound(3);
//#else
//    cbc_model->branchAndBound(0);
//#endif
//  } else {
//#ifndef CBC_VERSION_210PLUS
//    CbcMain0(*cbc_model);
//    std::string name, logLevel, presolveOnOff, preprocessOnOff, cutsOnOff, heurOnOff, solveOption;
//    name = "BBHelper_doBranchAndBoundYesCuts";
//    presolveOnOff = "-presolve=off";
//    preprocessOnOff = "-preprocess=off";
//    cutsOnOff = "-cuts=off";
//    heurOnOff = "-heur=off";
//    solveOption = "-solve";
//#ifdef TRACE
//    logLevel = "-loglevel=3";
//#else
//    logLevel = "-loglevel=0";
//#endif
//
//    int argc = 0;
//    const char** cbc_options = new const char*[20];
//    cbc_options[argc++] = name.c_str();
//    cbc_options[argc++] = logLevel.c_str();
//    cbc_options[argc++] = presolveOnOff.c_str();
//    cbc_options[argc++] = preprocessOnOff.c_str();
//    cbc_options[argc++] = cutsOnOff.c_str();
//    cbc_options[argc++] = heurOnOff.c_str();
//    cbc_options[argc++] = solveOption.c_str();
//
//    CbcMain1(argc, cbc_options, *cbc_model);
//    delete[] cbc_options;
//#endif
//  }
//
//  // Collect statistics
//  info.time = CoinCpuTime()
//    - cbc_model->getDblParam(CbcModel::CbcStartSeconds);
//  info.obj = cbc_model->getObjValue();
//  info.iters = cbc_model->getIterationCount();
//  info.nodes = cbc_model->getNodeCount();
//  //info.bound = cbc_model->getCutoff();
//
//  // Free
//  if (cbc_model) {
//    delete cbc_model;
//    cbc_model = NULL;
//  }
//} /* doBranchAndBoundYesCuts */
#endif // USE_CBC
