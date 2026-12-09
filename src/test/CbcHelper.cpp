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
#include <CbcCutGenerator.hpp>
#include <CglStored.hpp>

// Variable selection
#include <CbcBranchDefaultDecision.hpp>
#include <OsiChooseVariable.hpp>

// General strategy
#include <CbcStrategy.hpp>
#endif // USE_CBC

#ifdef USE_CBC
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
      // Cbc adds no generators of its own when strategy > 0, so any generator present here
      // is the CglStored generator holding the VPCs (see doBranchAndBoundWithUserCutsCbc).
      // It needs one root pass to hand over the VPCs (Gurobi also adds user cuts with Cuts = 0).
      cbc_model->setMaximumCutPassesAtRoot(cbc_model->numberCutGenerators() > 0 ? 1 : 0);
      cbc_model->setMaximumCutPasses(0);
      cbc_model->setWhenCuts(0);
    }

    // Presolve
    if (use_bb_option(strategy, BB_Strategy_Options::presolve_off)) {
      cbc_model->setTypePresolve(0);
    }

    // Feed the solver the best known objective value as a cutoff
    // best_bound is the best known IP objective value of the minimization problem
    // (initializeSolver negates the objective of a maximization problem),
    // so the cutoff sits above it: nodes whose LP bound exceeds best_bound + 1e-7 are pruned,
    // and a solution with value best_bound is still accepted. The tolerance is additive,
    // as in CPLEX (UpperCutoff = best_bound + 1e-7); Gurobi uses BestBdStop = best_bound - 1e-7.
    if (use_bb_option(strategy, BB_Strategy_Options::use_best_bound)) {
      if (!isInfinity(std::abs(best_bound))) {
        cbc_model->setCutoff(best_bound + 1e-7);
      }
    }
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
    bool last_root_pass_pending = false; // see event(): set at the last root pass Cbc allows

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
      if (this->last_root_pass_pending) {
        // After the last root pass Cbc allows, the bound after its cuts is the bound at the
        // last event at the root (the same way first_cut_pass is taken above)
        if (num_nodes == 0) {
          this->info.last_cut_pass = objValue;
        } else {
          this->last_root_pass_pending = false;
        }
      }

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
          // At this event, the cuts of this pass have been generated but not yet added,
          // so objValue is the bound after the previous pass
          this->info.root_passes++;
          this->info.last_cut_pass = objValue;
          // If this is the last root pass Cbc allows (e.g., exactly one pass with all_cuts_off),
          // no later generatedCuts event will record the bound after its cuts;
          // take it at the later events at the root instead
          const int max_root_passes = std::abs(model_->getMaximumCutPassesAtRoot());
          this->last_root_pass_pending = (max_root_passes > 0 && this->info.root_passes >= max_root_passes);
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
      this->first_lp_opt = -1 * params.get(doubleParam::INF); // was left uninitialized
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
        this->last_root_pass_pending = rhs->last_root_pass_pending;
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
        this->last_root_pass_pending = false;
      }
    } /* initialize */
    //@}
}; /* CbcUserCutEventHandler */

/// @brief Copy of \p cut without the entries whose coefficient is exactly 0 (the cut is unchanged)
static OsiRowCut withoutExplicitZeros(const OsiRowCut& cut) {
  OsiRowCut new_cut(cut);
  const int num_el = cut.row().getNumElements();
  const int* ind = cut.row().getIndices();
  const double* vals = cut.row().getElements();
  std::vector<int> new_ind;
  std::vector<double> new_vals;
  new_ind.reserve(num_el);
  new_vals.reserve(num_el);
  for (int i = 0; i < num_el; i++) {
    if (vals[i] != 0.) {
      new_ind.push_back(ind[i]);
      new_vals.push_back(vals[i]);
    }
  }
  if (static_cast<int>(new_ind.size()) < num_el) {
    new_cut.setRow(static_cast<int>(new_ind.size()), new_ind.data(), new_vals.data(), false);
  }
  return new_cut;
} /* withoutExplicitZeros */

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

  model.branchAndBound(params.get(intParam::VERBOSITY) > 0 ? 3 : 0);

  // Status of problem - 0 finished, 1 stopped, 2 difficulties
  const int optimstatus = model.status();
  if ((optimstatus == 0 || optimstatus == 1 || optimstatus == 2) &&
      (model.isProvenInfeasible() || model.isContinuousUnbounded() || model.isProvenDualInfeasible())) {
    error_msg(errorstring, "Cbc: Failed to optimize MIP.\n");
    writeErrorToLog(errorstring, params.logfile);
    exit(1);
  }

  // Collect statistics
  info.time = CoinCpuTime()
    - model.getDblParam(CbcModel::CbcStartSeconds);
  info.obj = model.getObjValue();
  info.bound = model.getBestPossibleObjValue();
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

  // Give the cuts to Cbc
  int vpc_generator_index = -1; // index of the CglStored generator holding the cuts, if any
  if (cuts && cuts->sizeCuts() > 0) {
    if (use_bb_option(strategy, BB_Strategy_Options::vpcs_as_rows)) {
      // Add the cuts as rows of the model
      model.solver()->applyCuts(*cuts);
      //applyCutsCustom(model.solver(), *cuts);
    } else {
      // Give the cuts to Cbc through a CglStored generator, added before any other generator.
      // howOften = -99: root only.
      // maximumTries = 1: the generator is switched off after its first root pass, so the cuts
      // are handed over in a single round, as Gurobi does (the callback adds them once, at the first
      // root node with an optimal LP). This does not limit Cbc's own generators, if any are on.
      // In that pass, CglStored returns the stored cuts violated by at least MIN_VIOL_ABS
      // at the root LP optimum (instead of CglStored's default 1e-5). Cbc then applies its own checks
      // to every generator's cuts (CbcCutGenerator::generateCuts), among them a root violation
      // tolerance of 1e-5, so cuts violated by less than that are still discarded by Cbc.
      // Entries that are exactly 0 are dropped first (the cut is unchanged): Cbc discards a cut
      // with a coefficient below 1e-5 on a column whose bound range is at least 100, and an explicit 0 counts.
      CglStored stored(model.getNumCols());
      for (int cut_ind = 0; cut_ind < cuts->sizeRowCuts(); cut_ind++) {
        stored.addCut(withoutExplicitZeros(cuts->rowCut(cut_ind)));
      }
      stored.setRequiredViolation(params.get(doubleConst::MIN_VIOL_ABS));
      model.addCutGenerator(&stored, -99, "VPCs (CglStored)"); // Cbc keeps a clone
      vpc_generator_index = model.numberCutGenerators() - 1;
      model.cutGenerator(vpc_generator_index)->setMaximumTries(1);
    }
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

  // Warn if Cbc did not keep all the cuts at the root (stderr only, not the log file)
  if (vpc_generator_index >= 0) {
    const int num_passed = cuts->sizeRowCuts();
    const int num_kept = model.cutGenerator(vpc_generator_index)->numberCutsInTotal();
    if (num_kept < num_passed) {
      warning_msg(warnstring,
          "Cbc: %d of %d VPCs were not kept at the root (CglStored returns only cuts violated by the root LP optimum, and Cbc discards some cuts).\n",
          num_passed - num_kept, num_passed);
    }
  }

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
      // No root pass of cuts: the event handler stored the root bound in both values
      // at the first node event (first_lp_opt is never set and was read uninitialized here)
      info.first_cut_pass = cb->info.first_cut_pass;
      info.last_cut_pass = cb->info.last_cut_pass;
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
