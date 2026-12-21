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

// MIP start (use_best_bound)
#include <CoinFileIO.hpp>
#include <OsiClpSolverInterface.hpp>
#include <sstream>
#include <unordered_map>

// The cbc executable's default cut generators and heuristics (all_cuts_on, heuristics_on).
// The Makefile defines CBC_TRUNK_6EA8F548PLUS for Cbc trunk commit 6ea8f548 (2026-11-12) or later, which exports
// the executable's setup code used here (resolveRootCutSettings, CbcSolver::configureCutGenerators and configureHeuristics,
// adaptive cut skip settings, and stopCutsDepth, the newest of them): the trunk executable's defaults then come from that code.
// With any other Cbc (2.10.x, or a trunk older than 6ea8f548), the Cbc 2.10.12 executable's defaults are set below, written out.
#ifdef CBC_TRUNK_6EA8F548PLUS
#include <algorithm> // std::max, std::min
#include <csignal>
#include <string>
#include <CbcParam.hpp>
#include <CbcSolver.hpp> // also CbcSolverCutSetup.hpp (resolveRootCutSettings)
#define CBC_EXECUTABLE_DEFAULTS_NAME "Cbc trunk executable defaults (>= 6ea8f548)"
#else
#include <algorithm> // std::min
#include <cmath> // std::fabs
#include <vector>
#include <CbcHeuristic.hpp> // CbcRounding
#include <CbcHeuristicDiveCoefficient.hpp>
#include <CbcHeuristicFPump.hpp>
#include <CbcHeuristicGreedy.hpp>
#include <CbcHeuristicRINS.hpp>
#include <CglClique.hpp> // CglFakeClique
#include <CglFlowCover.hpp>
#include <CglGomory.hpp>
#include <CglKnapsackCover.hpp>
#include <CglMixedIntegerRounding2.hpp>
#include <CglProbing.hpp>
#include <CglTwomir.hpp>
#include <CglZeroHalf.hpp>
#define CBC_EXECUTABLE_DEFAULTS_NAME "Cbc 2.10.12 executable defaults"
#endif // CBC_TRUNK_6EA8F548PLUS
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

#ifdef CBC_TRUNK_6EA8F548PLUS
/// @brief Initialize \p cbc as the Cbc trunk cbc executable does at startup,
/// so that its parameters hold the executable's defaults
/// @details CbcSolver::initialize() (formerly CbcMain0) sets the defaults of the executable on top of those of CbcParameters
/// (e.g., which cut generators and heuristics are on). It also installs Cbc's crash handler for SIGSEGV, SIGABRT and SIGFPE;
/// the handlers in place before the call are restored.
/// CbcSolver::run then changes a few of these defaults before it reads the command line ("Default strategy stuff",
/// CbcSolver.cpp:12000-12029 at Cbc commit 4ef9eb6); that block is inline in run(), so it is repeated here.
static void initializeAsCbcExecutable(CbcSolver& cbc) {
  typedef void (*SignalHandler)(int);
  const int signals[] = {SIGSEGV, SIGABRT, SIGFPE};
  SignalHandler old_handlers[3];
  for (int i = 0; i < 3; i++) {
    old_handlers[i] = std::signal(signals[i], SIG_DFL);
  }
  cbc.initialize();
  for (int i = 0; i < 3; i++) {
    if (old_handlers[i] != SIG_ERR) {
      std::signal(signals[i], old_handlers[i]);
    }
  }

  // As in CbcSolver::run (CbcSolver.cpp:12016-12027): the feasibility pump's tuning (1005043 instead of 1003)
  // and number of passes (30 when not set), the diving options, and preprocessing's tuning (unused here)
  CbcParameters& parameters = cbc.parameters();
  parameters[CbcParam::DIVEOPT]->setVal(2);
  if (parameters[CbcParam::FPUMPITS]->intVal() == 0) {
    parameters[CbcParam::FPUMPITS]->setVal(30);
  }
  parameters[CbcParam::FPUMPTUNE]->setVal(1005043);
  parameters[CbcParam::PROCESSTUNE]->setVal(7);
  parameters[CbcParam::PROBINGCUTS]->setVal("ifmove");
} /* initializeAsCbcExecutable */

/// @brief Add to \p cbc_model the cut generators that the Cbc trunk cbc executable adds by default,
/// after the generators already in \p cbc_model, and set the executable's default numbers of cut passes
/// @details The generators are installed by the executable's own code, CbcSolver::configureCutGenerators
/// (installCutGenerators in CbcSolverCutSetup.cpp), with the executable's default parameters held by \p cbc.
/// installCutGenerators tunes the i-th generator of the model it is given as the i-th generator it adds itself,
/// so it must be given a model with no generators. \p cbc_model may already hold the CglStored generator with the VPCs
/// (added first, see doBranchAndBoundWithUserCutsCbc), so the generators are installed on a scratch model with the same solver,
/// then copied, with all their settings, after the generators of \p cbc_model, which are left unchanged.
/// The cut passes are set as in CbcSolver::babConfigureSearchModel (CbcSolver.cpp:8674-8774 at Cbc commit 4ef9eb6).
static void addCbcExecutableCutGenerators(
    const VPCParametersNamespace::VPCParameters& params,
    CbcSolver& cbc,
    CbcModel* const cbc_model) {
  CbcParameters& parameters = cbc.parameters();

  // Install the generators on a scratch model
  CbcModel scratch(*cbc_model->solver());
  std::string choices;
  const CoinBronKerbosch::PivotingStrategy bk_pivoting = static_cast<CoinBronKerbosch::PivotingStrategy>(
      parameters[CbcParam::BKPIVOTINGSTRATEGY]->intVal()); // the executable's default is Weight
  cbc.configureCutGenerators(scratch, bk_pivoting, &choices);
  if (params.get(intParam::VERBOSITY) > 0 && !choices.empty()) {
    printf("Cbc cut generator setup: %s\n", choices.c_str());
  }

  // Cbc keeps two copies of each generator: the one it runs, which installCutGenerators tunes after adding it,
  // and the one as it was when added (CbcModel::virginGenerator_), from which a search restarted
  // by CbcHeuristic::smallBranchAndBound starts. gutsOfCopy(.., 2) makes the generators of as_added copies of the latter.
  CbcModel as_added(*cbc_model->solver());
  as_added.gutsOfCopy(scratch, 2);

  for (int i = 0; i < scratch.numberCutGenerators(); i++) {
    const CbcCutGenerator* const added = as_added.cutGenerator(i);
    cbc_model->addCutGenerator(added->generator(), added->howOften(), added->cutGeneratorName(),
        added->normal(), added->atSolution(), added->whenInfeasible(),
        added->howOftenInSub(), added->whatDepth(), added->whatDepthInSub());
    CbcCutGenerator* const generator = cbc_model->cutGenerator(cbc_model->numberCutGenerators() - 1);
    *generator = *scratch.cutGenerator(i); // all settings (and the tuned CglCutGenerator)
    generator->refreshModel(cbc_model);
    generator->generator()->refreshSolver(cbc_model->solver()); // refreshModel skips this for a generator that is off
  }

  // Model settings made by installCutGenerators
  cbc_model->setCutPoolFilterSettings(scratch.cutPoolFilterSettings());
  if (scratch.specialOptions() & 64) { // dominated cuts (off by default)
    cbc_model->setSpecialOptions(cbc_model->specialOptions() | 64);
  }

  // Cut passes, as the executable sets them after installing the generators
  // (passCuts and minDrop are `auto' by default: resolved from the size and the LP value of the problem)
  const CbcRootCutSettings root_cuts = resolveRootCutSettings(*cbc_model, parameters);
  cbc_model->setMaximumCutPassesAtRoot(root_cuts.passes);
  cbc_model->setMinimumDrop(root_cuts.minimumDrop);
  cbc_model->setRootCutDropPatience(root_cuts.dropPatience);
  cbc_model->setMaximumCutPasses(parameters[CbcParam::CUTPASSINTREE]->intVal());
  cbc_model->setStopCutsDepth(parameters[CbcParam::STOPCUTSDEPTH]->intVal());

  // Where cuts are generated in the tree, as in CbcSolver::babConfigureSearchModel (CbcSolver.cpp:8661-8663, 9019-9038)
  // with the default extra1 (-1): with the default strategy (1), whenCuts is 999998, which CbcModel replaces
  // after the root by a depth chosen from how useful the root cuts were (CbcModel.cpp:11099-11142)
  const int both_flags = std::max(std::min(parameters[CbcParam::EXPERIMENT]->intVal(), 1),
      parameters[CbcParam::STRATEGY]->modeVal());
  if (parameters[CbcParam::EXTRA1]->intVal() == -1 && both_flags >= 1) {
    cbc_model->setWhenCuts(999998);
  }

  // Adaptive root cut-generator skip, on by default in the executable and off by default for a CbcModel
  // (CbcModel::serialCuts, CbcModel.cpp:11617-11644): a generator that has produced no cut in several consecutive
  // root passes is skipped for a growing number of passes; models with fewer than 500 columns are exempt.
  // The executable sets its thresholds from the cutSkip* parameters (CbcSolver.cpp:8951-8959) and moreSpecialOptions2
  // from moreMipOptions2 (CbcSolver.cpp:10813-10814), whose default 4194304 (CbcParameters.cpp:999) is the bit that turns it on.
  // Only that bit is taken here; the other bits of moreSpecialOptions2 are not cut settings.
  // The VPC generator is not affected: it is called in the first root pass only, and the skip puts a generator on hold
  // only from root pass minTries (3) on, after missThreshold (3) consecutive passes without a cut.
  CbcCutAdaptiveSkipSettings skip;
  skip.minTries = parameters[CbcParam::CUTSKIPMINTRIES]->intVal();
  skip.missThreshold = parameters[CbcParam::CUTSKIPMISSTHRESHOLD]->intVal();
  skip.initialPeriod = parameters[CbcParam::CUTSKIPINITIALPERIOD]->intVal();
  skip.maxPeriod = parameters[CbcParam::CUTSKIPMAXPERIOD]->intVal();
  skip.minCols = parameters[CbcParam::CUTSKIPMINCOLS]->intVal();
  cbc_model->setCutAdaptiveSkipSettings(skip);
  cbc_model->setCutGeneratorAdaptiveSkip((parameters[CbcParam::MOREMOREMIPOPTIONS]->intVal() & 4194304) != 0);
} /* addCbcExecutableCutGenerators */
#else // not CBC_TRUNK_6EA8F548PLUS: the Cbc 2.10.12 executable's defaults, written out
// Read from CbcSolver.cpp and CbcSolverHeuristics.cpp at Cbc tag releases/2.10.12 (782d275a), for `cbc file.mps -solve`
// (CoinSolve.cpp: CbcMain0, then CbcMain1). Line numbers below refer to that tag.
// Every class and setter used here exists in Cbc 2.10.12 and in Cbc trunk from the 2.10 branch point (2019) on, with its Cgl,
// so no version macro is needed inside this block.

/// @brief Add to \p cbc_model the cut generators that the Cbc 2.10.12 cbc executable adds by default,
/// after the generators already in \p cbc_model, and set the executable's default numbers of cut passes
/// @details The executable's generators and their settings (CbcSolver.cpp:1775-1860 and 1890-1892), added at ifmove (howOften -98)
/// in the order of CbcSolver.cpp:5253-5531, then tuned as in CbcSolver.cpp:5536-5556 (switch-off threshold, inaccuracy, timing).
/// The VPC generator, if any, comes first and is left unchanged.
static void addCbc21012ExecutableCutGenerators(CbcModel* const cbc_model) {
  const int num_cols = cbc_model->getNumCols();
  const int if_move = -98; // translate[3], action "ifmove", the default of all eight
  const int first = cbc_model->numberCutGenerators();
  std::vector<int> switch_off; // setSwitchOffIfLessThan
  std::vector<int> inaccuracy; // setInaccuracy

  CglProbing probing;
  probing.setUsingObjective(1);
  probing.setMaxPass(1);
  probing.setMaxPassRoot(1);
  probing.setMaxProbe(123); // 10 (:1787), then 123 (:5261)
  probing.setMaxProbeRoot(123); // 50 (:1788), then 123 (:5260)
  probing.setMaxLook(10);
  probing.setMaxLookRoot(20); // 50 and 10 (:1791-1792), then 20 (:5262)
  probing.setMaxElements(200);
  probing.setMaxElementsRoot(300);
  probing.setRowCuts(3);
  cbc_model->addCutGenerator(&probing, if_move, "Probing");
  switch_off.push_back(0); inaccuracy.push_back(5);

  CglGomory gomory;
  gomory.setLimitAtRoot(num_cols > 5000 ? 2000 : 1000); // :1777, :5304
  gomory.setLimit(50);
  gomory.setAwayAtRoot(0.005); // :1890
  cbc_model->addCutGenerator(&gomory, if_move, "Gomory");
  switch_off.push_back(0); inaccuracy.push_back(3);

  CglKnapsackCover knapsack;
  cbc_model->addCutGenerator(&knapsack, if_move, "Knapsack");
  switch_off.push_back(-2); inaccuracy.push_back(1);

  CglFakeClique clique(NULL, false);
  clique.setStarCliqueReport(false);
  clique.setRowCliqueReport(false);
  clique.setMinViolation(0.1);
  cbc_model->addCutGenerator(&clique, if_move, "Clique");
  switch_off.push_back(0); inaccuracy.push_back(0);

  CglMixedIntegerRounding2 mir(1, true, 1);
  mir.setDoPreproc(1);
  cbc_model->addCutGenerator(&mir, if_move, "MixedIntegerRounding2");
  switch_off.push_back(0); inaccuracy.push_back(2);

  CglFlowCover flow_cover;
  cbc_model->addCutGenerator(&flow_cover, if_move, "FlowCover");
  switch_off.push_back(0); inaccuracy.push_back(2);

  CglTwomir twomir;
  twomir.setMaxElements(250);
  twomir.setAwayAtRoot(0.005); // :1891-1892
  twomir.setAway(0.01);
  cbc_model->addCutGenerator(&twomir, if_move, "TwoMirCuts");
  switch_off.push_back(1); inaccuracy.push_back(4);

  CglZeroHalf zero_half;
  cbc_model->addCutGenerator(&zero_half, if_move, "ZeroHalf");
  cbc_model->cutGenerator(cbc_model->numberCutGenerators() - 1)->setNeedsRefresh(true);
  switch_off.push_back(2); inaccuracy.push_back(5);

  // Tuning of the generators just added (CbcSolver.cpp:5536-5556); each is at -98, so its switch-off threshold is set.
  // The copies Cbc keeps of the generators as added (used if a search is restarted) are not tuned, as in the executable.
  for (int i = 0; i < static_cast<int>(switch_off.size()); i++) {
    CbcCutGenerator* const generator = cbc_model->cutGenerator(first + i);
    generator->setSwitchOffIfLessThan(switch_off[i]);
    generator->setInaccuracy(inaccuracy[i]);
    generator->setTiming(true);
  }

  // Cut passes (CbcSolver.cpp:5558-5575): at the root, always 100 below 500 columns, else up to 100 (below 5000 columns)
  // or 50 while the objective moves by the minimum drop; 4 in the tree
  cbc_model->setMinimumDrop(std::min(5.0e-2, std::fabs(cbc_model->solver()->getObjValue()) * 1.0e-5 + 1.0e-5));
  if (num_cols < 500) {
    cbc_model->setMaximumCutPassesAtRoot(-100);
  } else if (num_cols < 5000) {
    cbc_model->setMaximumCutPassesAtRoot(100);
  } else {
    cbc_model->setMaximumCutPassesAtRoot(50);
  }
  cbc_model->setMaximumCutPasses(4);

  // Where cuts are generated in the tree (CbcSolver.cpp:5754-5775): with the defaults extra1 -1, experiment 0 and strategy 1,
  // whenCuts is 999998, which CbcModel replaces after the root by a depth chosen from how useful the root cuts were
  cbc_model->setWhenCuts(999998);
} /* addCbc21012ExecutableCutGenerators */

/// @brief Add to \p cbc_model the heuristics that the Cbc 2.10.12 cbc executable adds by default
/// @details doHeuristics(model, 1, ...) (CbcSolverHeuristics.cpp:1166-1705, called at CbcSolver.cpp:5229) with the executable's
/// defaults: feasibility pump, rounding, greedy cover and greedy equality (CbcMain0, CbcSolver.cpp:10853-10855),
/// DiveCoefficient and RINS (CbcSolver.cpp:1912-1915); the pump's tuning 1005043, 30 passes and dive option 2 (CbcSolver.cpp:1902-1907).
/// Combine solutions and all other heuristics are off.
static void addCbc21012ExecutableHeuristics(CbcModel* const cbc_model) {
  // Feasibility pump (CbcSolverHeuristics.cpp:1199-1376). Its tuning 1005043 decodes as accumulate 1, 5 + 1 retries
  // with absolute increment 0, options 40 (moreTune is 0), and fixing 3 (when 13); fractionSmall is smallBaB (0.5)
  CbcHeuristicFPump pump(*cbc_model);
  pump.setFractionSmall(0.5);
  pump.setMaximumPasses(30);
  pump.setAccumulate(1);
  pump.setAbsoluteIncrement(0.0);
  pump.setMaximumRetries(6);
  pump.setFeasibilityPumpOptions(40);
  pump.setWhen(13);
  pump.setHeuristicName("feasibility pump");
  cbc_model->addHeuristic(&pump);

  CbcRounding rounding(*cbc_model); // :1379-1383
  rounding.setHeuristicName("rounding");
  cbc_model->addHeuristic(&rounding);

  CbcHeuristicGreedyCover greedy_cover(*cbc_model); // :1385-1392
  greedy_cover.setHeuristicName("greedy cover");
  CbcHeuristicGreedyEquality greedy_equality(*cbc_model);
  greedy_equality.setHeuristicName("greedy equality");
  cbc_model->addHeuristic(&greedy_cover);
  cbc_model->addHeuristic(&greedy_equality);

  CbcHeuristicDiveCoefficient dive_coefficient(*cbc_model); // :1551-1561, diveOpt 2 and diveSolves 100
  dive_coefficient.setHeuristicName("DiveCoefficient");
  dive_coefficient.setWhen(2);
  dive_coefficient.setMaxIterations(100);
  cbc_model->addHeuristic(&dive_coefficient);

  CbcHeuristicRINS rins(*cbc_model); // :1624-1635
  rins.setHeuristicName("RINS");
  rins.setFractionSmall(0.5);
  rins.setDecayFactor(5.0);
  cbc_model->addHeuristic(&rins);
} /* addCbc21012ExecutableHeuristics */
#endif // CBC_TRUNK_6EA8F548PLUS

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
      // Cbc adds no generators of its own when strategy > 0 (all_cuts_on is ignored when all_cuts_off is set),
      // so any generator present here is the CglStored generator holding the VPCs (see doBranchAndBoundWithUserCutsCbc).
      // It needs one root pass to hand over the VPCs (Gurobi also adds user cuts with Cuts = 0).
      cbc_model->setMaximumCutPassesAtRoot(cbc_model->numberCutGenerators() > 0 ? 1 : 0);
      cbc_model->setMaximumCutPasses(0);
      cbc_model->setWhenCuts(0);
    }

    // Cbc adds no cut generators or heuristics of its own when no CbcStrategy is set (strategy > 0).
    // all_cuts_on and heuristics_on add those that the cbc executable adds by default (`cbc file.mps -solve`):
    // with Cbc trunk 6ea8f548 or later, those of the trunk executable, with its own code and default parameters;
    // with any other Cbc, those of the Cbc 2.10.12 executable, written out above.
    // Each is ignored when its "off" counterpart is also set (main.cpp never sets both; a strategy given as a number can).
    const bool add_cuts = use_bb_option(strategy, BB_Strategy_Options::all_cuts_on)
      && !use_bb_option(strategy, BB_Strategy_Options::all_cuts_off);
    const bool add_heuristics = use_bb_option(strategy, BB_Strategy_Options::heuristics_on)
      && !use_bb_option(strategy, BB_Strategy_Options::heuristics_off);
    if (use_bb_option(strategy, BB_Strategy_Options::all_cuts_on) && !add_cuts) {
      warning_msg(warnstring,
          "Cbc: both all_cuts_off and all_cuts_on are set (bb_strategy %d); all_cuts_off is used.\n",
          params.get(intParam::BB_STRATEGY));
    }
    if (use_bb_option(strategy, BB_Strategy_Options::heuristics_on) && !add_heuristics) {
      warning_msg(warnstring,
          "Cbc: both heuristics_off and heuristics_on are set (bb_strategy %d); heuristics_on is ignored.\n",
          params.get(intParam::BB_STRATEGY));
    }
    if (add_cuts || add_heuristics) {
      static bool reported = false;
      if (!reported) {
        printf("Cbc: bb_strategy all_cuts_on and heuristics_on use the %s.\n", CBC_EXECUTABLE_DEFAULTS_NAME);
        reported = true;
      }
#ifdef CBC_TRUNK_6EA8F548PLUS
      OsiClpSolverInterface* const clp_solver = dynamic_cast<OsiClpSolverInterface*>(cbc_model->solver());
      if (!clp_solver) {
        warning_msg(warnstring,
            "Cbc: all_cuts_on and heuristics_on need an OsiClpSolverInterface; they are ignored.\n");
      } else {
        CbcSolver cbc(*clp_solver);
        initializeAsCbcExecutable(cbc);
        if (add_cuts) {
          // After the CglStored generator holding the VPCs, if any, which still runs in exactly one root pass
          // (its maximumTries is 1, and the generators added here do not change it)
          addCbcExecutableCutGenerators(params, cbc, cbc_model);
        }
        if (add_heuristics) {
          // As in CbcSolver::babConfigureSearchModel (CbcSolver.cpp:8655): doHeuristics (CbcSolverHeuristics.cpp:1241), type 1, adds them
          cbc.configureHeuristics(cbc_model, 1);
        }
      }
#else
      if (add_cuts) {
        // After the CglStored generator holding the VPCs, if any, as above
        addCbc21012ExecutableCutGenerators(cbc_model);
      }
      if (add_heuristics) {
        addCbc21012ExecutableHeuristics(cbc_model);
      }
#endif // CBC_TRUNK_6EA8F548PLUS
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
      // Caution: this relies on Cbc never restarting the root search. If specialOptions bit 512 ("try reduced model",
      // which the cbc executable sets) were ever set on this model, root restarts would become reachable
      // (CbcModel.cpp:4313, 1516-1545 at Cbc trunk 4ef9eb6). The restart, CbcHeuristic::smallBranchAndBound(.., -1),
      // calls gutsOfCopy(*model_, 2) (CbcHeuristic.cpp:1431), which rebuilds this generator from its copy as added
      // (howOften -99) with maximumTries already spent (0, i.e., no limit), so it would hand over the VPCs in every
      // root pass of a preprocessed model whose column indices differ from those of the VPCs.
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
