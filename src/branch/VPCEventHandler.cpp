/**
 * @file VPCEventHandler.cpp
 * @brief Custom event handler for Cbc
 * @author A. M. Kazachkov
 * @date 2019-02-24
 */
// For saving the information on the tree
#include "VPCEventHandler.hpp"
#include "PartialBBDisjunction.hpp"
#include "SolverHelper.hpp"
#include "utility.hpp"
#include "VPCError.hpp" // fail
#include "DisjunctionUtility.hpp" // helpers for saving the full tree
#include <memory> // unique_ptr, make_unique (C++14)

#include <OsiAuxInfo.hpp> // solver characteristics OsiBab

#ifdef USE_CBC
#include <CbcModel.hpp>
#include <CbcTree.hpp>
#include <CbcFeasibilityBase.hpp>
#include <CbcSimpleInteger.hpp>
#include <CbcBranchDynamic.hpp> // CbcDynamicPseudoCostBranchingObject
#include <OsiChooseVariable.hpp>
#endif // USE_CBC

#ifdef USE_CLP
#include <OsiClpSolverInterface.hpp>
#endif

#include "CglVPC.hpp"

using namespace VPCParametersNamespace;

namespace {
/// @brief Value of CbcEventHandler::progress if this Cbc has it, and -1 otherwise
/// @details Cbc master added CbcEventHandler::progress on 2026-10-16 (coin-or/Cbc@b20498e);
/// older Cbc versions (e.g., 2.10) do not have it, so detect it at compile time instead of naming it directly
template <typename T>
constexpr auto progressEventValue(int) -> decltype(static_cast<int>(T::progress)) {
  return static_cast<int>(T::progress);
}
template <typename T>
constexpr int progressEventValue(long) {
  return -1;
}
constexpr int kCbcProgressEvent = progressEventValue<CbcEventHandler>(0);
} // namespace

/**
 * @details Set statistics when a child will be counted.
 * The ids and node numbers matching correctly with Cbc's statistics strongly depends on where we call this from.
 */
void setNodeStatistics(NodeStatistics& stats, const CbcNode* const node,
    const CbcModel* const model, const std::vector<NodeStatistics>& stats_vec,
    const std::vector<double>& originalLB, const std::vector<double>& originalUB,
    const bool will_create_child, const bool solution_is_found) {
  CbcNodeInfo* nodeInfo = node->nodeInfo();
  if (!nodeInfo) { // say infeasible
    return;
  }
  CbcNodeInfo* parentNodeInfo = nodeInfo->parent();
  if (parentNodeInfo) {
    stats.parent_id = parentNodeInfo->nodeNumber();
  }

  // Cbc is not consistent with way; "down" could be a 0 or a -1
  const OsiBranchingObject* branch = node->branchingObject();
  if (!branch) {
    error_msg(errorstring, "Expected branch to not be NULL in setNodeStatistics.\n");
    //writeErrorToLog(errorstring, owner->params.logfile);
    exit(1);
  }
  stats.branch_index = branch->branchIndex();
  const OsiTwoWayBranchingObject* osi_branch = dynamic_cast<const OsiTwoWayBranchingObject*>(branch);
  const CbcBranchingObject* cbc_branch = dynamic_cast<const CbcBranchingObject*>(branch);

  double prevLB, prevUB;
  if (osi_branch) {
    stats.variable = osi_branch->columnNumber();
    stats.way = (stats.branch_index == 0) ? osi_branch->firstBranch() : !osi_branch->firstBranch();

    const OsiSimpleInteger* obj =
        dynamic_cast<const OsiSimpleInteger*>(branch->originalObject());
    prevLB = obj->originalLowerBound();
    prevUB = obj->originalUpperBound();
  } /* osi_branch */
  else {
    stats.way = node->way();
    stats.variable = cbc_branch->variable();

    const CbcSimpleInteger* obj =
        dynamic_cast<const CbcSimpleInteger*>(branch->originalObject());
    if (obj) {
      prevLB = obj->originalLowerBound();
      prevUB = obj->originalUpperBound();
    } else {
      const CbcDynamicPseudoCostBranchingObject* dyn_branch =
          dynamic_cast<const CbcDynamicPseudoCostBranchingObject*>(branch);
      if (dyn_branch && dyn_branch->object()) {
        prevLB = dyn_branch->object()->originalLowerBound();
        prevUB = dyn_branch->object()->originalUpperBound();
      } else {
        // We get here, for example, if model has branchingMethod without a chooseMethod and numberBeforeTrusted = 0,
        // or there is no branchingMethod at all
        // I am not sure the below is right, but let us just pull this information from the solver for now
        prevLB = model->solver()->getColLower()[stats.variable];
        prevUB = model->solver()->getColUpper()[stats.variable];
      }
    }
  } /* cbc_branch */

  if (stats.branch_index == 0) {
    stats.id = nodeInfo->nodeNumber();
    stats.orig_id = stats.id;
    stats.number = model->getNodeCount();
    changedBounds(stats, model->solver(), originalLB, originalUB);
  } else {
    // We are coming from a place where this has not been incremented yet after child will be created
    stats.id = model->getNodeCount2() + will_create_child;
    //stats.number = stats_vec[node->nodeNumber()].number;
    int prev_stat_id = nodeInfo->nodeNumber();
    if (prev_stat_id < 0) {
      error_msg(errorstring, "Branch index is 1 but node has no previous number.\n");
      //writeErrorToLog(errorstring, owner->params.logfile);
      exit(1);
    }
    /*
    if (prev_stat_id < 0) { // I don't think we ever get here...
      const NodeStatistics origStat = stats_vec[stats_vec.size() - 1];
      prev_stat_id = origStat.parent_id;
    }
    */
    stats.orig_id = prev_stat_id;
    stats.number = stats_vec[prev_stat_id].number;
  }

  stats.value = branch->value();
  stats.lb = (stats.way > 0) ? std::ceil(branch->value()) : prevLB;
  stats.ub = (stats.way > 0) ? prevUB : std::floor(branch->value());
  //stats.lb = model->solver()->getColLower()[stats.variable];
  //stats.ub = model->solver()->getColUpper()[stats.variable];

  stats.depth = node->depth();
  stats.obj = node->objectiveValue();
  if (model->getObjValue() < 1e30) {
    stats.integer_obj = model->getObjValue();
  }
  stats.found_integer_solution = solution_is_found;

  if (!stats_vec.empty()) {
    assert(stats.id == stats_vec[stats_vec.size()-1].id + 1);
  }

  stats.status = "normal";
} /* setNodeStatistics */

/**
 * @details Set statistics when a child will not be counted (but the node number does go up).
 * 
 * Since this node is pruned, we only set id, orig_id, parent_id, number, depth, obj.
 * For the integer-feasible nodes, we record the integer_obj.
 * We store the changed bounds but this may be inaccurate.
 */
void setPrunedNodeStatistics(NodeStatistics& stats,
    const CbcNode* const parent_node, const CbcModel* const model,
    //const std::vector<NodeStatistics>& stats_vec,
    const bool prune_by_integrality, const std::vector<double>& originalLB,
    const std::vector<double>& originalUB, const double obj,
    const bool solution_is_found,
    const VPCEventHandler::PruneNodeOption& pruneReason) {
  CbcNodeInfo* parentNodeInfo = parent_node->nodeInfo();
  if (!parentNodeInfo) { // say infeasible
    return;
  }

  stats.id = model->getNodeCount2();
  stats.orig_id = stats.id;
  stats.number = model->getNodeCount();
  stats.parent_id = parentNodeInfo->nodeNumber();
  stats.depth = parent_node->depth() + 1;
  stats.branch_index = 0;
  if (prune_by_integrality) {
    stats.integer_obj = obj; // when a sol is found during sb, model has not yet been updated to reflect the value
  } else if (model->getObjValue() < 1e30) {
    stats.integer_obj = model->getObjValue();
  }
  stats.found_integer_solution = solution_is_found || prune_by_integrality;

  stats.obj = obj;
  if (prune_by_integrality) {
    changedBounds(stats, model->solver(), originalLB, originalUB);
  }

  stats.status = "unknown";
  if (pruneReason == VPCEventHandler::PruneNodeOption::PRUNE_BY_INFEASIBILITY) {
    stats.status = "infeas";
  }
  else if (pruneReason == VPCEventHandler::PruneNodeOption::PRUNE_BY_BOUND) {
    stats.status = "bound";
  }
  else if (pruneReason == VPCEventHandler::PruneNodeOption::PRUNE_BY_INTEGRALITY) {
    stats.status = "integ";
  }
} /* setPrunedNodeStatistics */

void printNodeStatistics(const std::vector<NodeStatistics>& stats) {
  printNodeStatistics(stats, true, stdout);
} /* printNodeStatistics (useful to have for debug purposes) */

/// @details Prints header for table of node statistics,
/// then calls printNodeStatistics(const NodeStatistics&, const bool, FILE*).
void printNodeStatistics(const std::vector<NodeStatistics>& stats,
    const bool print_bounds, FILE* myfile) {
  if (stats.size() == 0 || myfile == NULL) {
    return;
  }

  const int WIDTH = 10;
  const std::string obj = stringValue(stats[0].obj, "%-1.3f");
  const int OBJ_WIDTH = obj.length() >= WIDTH - 1 ? obj.length() + 2 : WIDTH;
  const std::string int_obj = stringValue(stats[0].integer_obj, "%-1.3f");
  const int INT_OBJ_WIDTH = int_obj.length() >= WIDTH - 1 ? int_obj.length() + 2 : WIDTH;
  const std::string val = stringValue(stats[0].value, "%-1.3f");
  const int VAL_WIDTH = val.length() >= WIDTH - 1 ? val.length() + 2 : WIDTH;
  const std::string lb = stringValue(stats[0].lb, "%.0f");
  const int LB_WIDTH = lb.length() + 2;
  const std::string ub = stringValue(stats[0].ub, "%.0f");
  const int UB_WIDTH = ub.length() + 2;

  fprintf(myfile, "%-*.*s%-*.*s%-*.*s%-*.*s%-*.*s%-*.*s%-*.*s%-*.*s%-*.*s%-*.*s%-*.*s%-*.*s%-*.*s%-*.*s%-*.*s",
          WIDTH, WIDTH, "id",
          WIDTH, WIDTH, "parent",
          WIDTH, WIDTH, "depth",
          WIDTH, WIDTH, "variable",
          WIDTH, WIDTH, "branch",
          WIDTH, WIDTH, "way",
          OBJ_WIDTH, OBJ_WIDTH, "obj",
          VAL_WIDTH, VAL_WIDTH, "value",
          LB_WIDTH, LB_WIDTH, "lb",
          UB_WIDTH, UB_WIDTH, "ub",
          WIDTH, WIDTH, "orig_id",
          WIDTH, WIDTH, "number",
          INT_OBJ_WIDTH, INT_OBJ_WIDTH, "int_obj",
          WIDTH, WIDTH, "int_found",
          WIDTH, WIDTH, "status");
  if (print_bounds) {
    fprintf(myfile, "%-*.*s", WIDTH, WIDTH, "bounds");
  }
  fprintf(myfile, "\n");
  for (int i = 0; i < (int) stats.size(); i++) {
    printNodeStatistics(stats[i], print_bounds, myfile);
  }
} /* printNodeStatistics (vector) */

/// @details Must have width of each statistic printed line up with the header (assumed to be) printed earlier
void printNodeStatistics(
    /// [in] node that we print statistics for
    const NodeStatistics& stats, 
    /// [in] should the string NodeStatistics::changed_bounds be printed?
    const bool print_bounds,
    /// [in] output file
    FILE* myfile) {
  if (myfile == NULL) {
    return;
  }
  const int WIDTH = 10;
  const std::string obj = stringValue(stats.obj, "%-1.3f");
  const int OBJ_WIDTH = obj.length() >= WIDTH - 1 ? obj.length() + 2 : WIDTH;
  const std::string int_obj = stringValue(stats.integer_obj, "%-1.3f");
  const int INT_OBJ_WIDTH = int_obj.length() >= WIDTH - 1 ? int_obj.length() + 2 : WIDTH;
  const std::string val = stringValue(stats.value, "%-1.3f");
  const int VAL_WIDTH = val.length() >= WIDTH - 1 ? val.length() + 2 : WIDTH;
  const std::string lb = stringValue(stats.lb, "%.0f");
  const int LB_WIDTH = lb.length() + 2;
  const std::string ub = stringValue(stats.ub, "%.0f");
  const int UB_WIDTH = ub.length() + 2;

  fprintf(myfile, "% -*d% -*d% -*d% -*d% -*d%-*.*s%-*.*s%-*.*s%-*.*s%-*.*s% -*d% -*d%-*.*s% -*d%-*.*s",
          WIDTH, stats.id,
          WIDTH, stats.parent_id,
          WIDTH, stats.depth,
          WIDTH, stats.variable,
          WIDTH, stats.branch_index,
          WIDTH, WIDTH, ((stats.way <= 0) ? "down" : "up"),
          OBJ_WIDTH, OBJ_WIDTH, obj.c_str(),
          VAL_WIDTH, VAL_WIDTH, val.c_str(),
          LB_WIDTH, LB_WIDTH, lb.c_str(),
          UB_WIDTH, UB_WIDTH, ub.c_str(),
          WIDTH, stats.orig_id,
          WIDTH, stats.number,
          INT_OBJ_WIDTH, INT_OBJ_WIDTH, int_obj.c_str(),
          WIDTH, (int) stats.found_integer_solution,
          WIDTH, WIDTH, stats.status.c_str());
  if (print_bounds) {
    fprintf(myfile, "%-*s", WIDTH, stats.changed_bounds.c_str());
  }
  fprintf(myfile, "\n");
} /* printNodeStatistics (single) */

/**
 * @details We are assuming here that none of the original columns have been deleted or anything,
 * and that we are only tracking the bound changes for the original columns.
 * The result may be incorrect for pruned nodes when, for example, an integer solution is found during strong branching.
 */
void changedBounds(
    /// Current node statistics
    NodeStatistics& stats,
    /// Current solver state in branch-and-bound
    const OsiSolverInterface* const solver,
    /// Original lower bounds on variables
    const std::vector<double>& originalLB,
    /// Original upper bounds on variables
    const std::vector<double>& originalUB) {
  stats.changed_bounds = "";
  const double* lower = solver->getColLower();
  const double* upper = solver->getColUpper();
  const int num_cols = originalLB.size();
  for (int i = 0; i < num_cols; i++) {
    const std::string variable = stringValue(i);
    if (!isVal(lower[i], originalLB[i])) {
      const std::string value = stringValue(lower[i], "%.0f");
      stats.changed_bounds += "(" + variable + ", l, " + value + "), ";
      stats.changed_var.push_back(i);
      stats.changed_bound.push_back(0);
      stats.changed_value.push_back(lower[i]);
    }
    if (!isVal(upper[i], originalUB[i])) {
      const std::string value = stringValue(upper[i], "%.0f");
      stats.changed_bounds += "(" + variable + ", u, " + value + "), ";
      stats.changed_var.push_back(i);
      stats.changed_bound.push_back(1);
      stats.changed_value.push_back(upper[i]);
    }
  }
} /* changedBounds (solver version) */

/************************************************************/
// <!---------- Implement the methods for VPCEventHandler which we use to exit early and save information ---------->
VPCEventHandler::VPCEventHandler () : CbcEventHandler() {
  initialize(NULL);
} /* default constructor */

VPCEventHandler::VPCEventHandler(PartialBBDisjunction* const disj,
    const int maxNumLeafNodes, const double maxTime, const bool saveFullTree) :
    CbcEventHandler() {
  initialize(NULL);
  this->owner = disj;
  this->maxNumLeafNodes_ = maxNumLeafNodes;
  this->maxTime_ = maxTime;
  this->saveFullTree_ = saveFullTree;
} /* VPCEventHandler-specific constructor */

VPCEventHandler::VPCEventHandler (const VPCEventHandler & rhs) : CbcEventHandler(rhs) {
  initialize(&rhs);
} /* copy constructor */

VPCEventHandler::VPCEventHandler(CbcModel * model) : CbcEventHandler(model) {
  try {
    initialize(dynamic_cast<VPCEventHandler*>(model->getEventHandler()));
  } catch (std::exception& e) {
    initialize(NULL);
  }
} /* constructor with pointer to model */

VPCEventHandler::~VPCEventHandler () {
  if (originalSolver_) {
    delete originalSolver_;
    originalSolver_ = NULL;
  }
//  if (cuts_) {
//    delete cuts_;
//    cuts_ = NULL;
//  }
//  for (int i = 0; i < (int) bases_.size(); i++) {
//    if (bases_[i]) {
//      delete bases_[i];
//    }
//  }
//  bases_.resize(0);
  //integerFeasibleSolutions_.resize(0);
} /* destructor */

VPCEventHandler& VPCEventHandler::operator=(const VPCEventHandler& rhs) {
  if (this != &rhs) {
    CbcEventHandler::operator=(rhs);
  }
  initialize(&rhs);
  return *this;
} /* assignment */

CbcEventHandler* VPCEventHandler::clone() const {
  return new VPCEventHandler(*this);
} /* clone */

/**
 * @details We need to track:
 *   1. the dual bound at each node
 *   2. branching variable and direction at each node
 *   3. which nodes are pruned (by bound, infeasibility, or integrality)
 *   4. the best integer-feasible solution found and its objective value
 *       -- only the best, because all others are effectively pruned by bound then
 *
 * We will stop when either the limit on leaf nodes (disjunctive terms) or time is reached.
 *
 * Questions / Challenges / Comments:
 *  * Is it necessary to track beforeSolution2? Maybe solution is enough...
 *  * If at any point (newNode->objectiveValue() >= getCutoff()), then that node will be pruned
 *    We have access to newNode in only a few places...
 *  * anyAction = chooseBranch

  Returns CbcAction based on one of the following CbcEvents
    enum CbcEvent {
      *! Processing of the current node is complete. amk: Called within CbcModel::doOneNode.
      node = 200,
      *! A tree status interval has arrived.
      *! amk: Called within CbcModel::branchAndBound.
      *! amk: At this point, we know the next step will be picking the next leaf node to branch on using tree_->bestNode(cutoff);
      *! amk: We may not reach a treeStatus interval if stoppingCriterionReached() is true after doOneNode is called (below the treeStatus event).
      *! amk: If stoppingCriterionReached(), the tree is destroyed in tree_->cleanTree().
      treeStatus,
      *! A solution has been found.
      solution,
      *! A heuristic solution has been found.
      heuristicSolution,
      *! A solution will be found unless user takes action (first check).
      beforeSolution1,
      *! A solution will be found unless user takes action (thorough check).
      beforeSolution2,
      *! After failed heuristic.
      afterHeuristic,
      *! On entry to small branch and bound.
      smallBranchAndBound,
      *! After a pass of heuristic.
      heuristicPass,
      *! When converting constraints to cuts.
      convertToCuts,
      *! Having generated cuts, allows user to think. // amk: added in Cbc 2.10
      generatedCuts,
      *! End of search.
      endSearch,
      *! amk: Cbc master also has startUp, afterRootCuts, and (since 2026-10-16) progress.
      *! amk: progress is fired on incumbents, dual bound changes, and a 1 s heartbeat; if the handler returns stop,
      *! amk: Cbc ends the search (sayEventHappened) with status 1 (secondary status 5) instead of 5,
      *! amk: so we always return noAction for it (issue #103). After our own stop at treeStatus, Cbc still processes one more node,
      *! amk: and an incumbent found there (e.g., in strong branching) fires progress.
    } ;
 */
CbcEventHandler::CbcAction
VPCEventHandler::event(CbcEvent whichEvent) {
//  printf("\n####################### WHERE FROM: %d #######\n", (int) whichEvent);
  // Cbc's progress event is informational for us: ignore it, and never answer it with stop.
  // A stop returned for it makes Cbc report status 1 instead of 5 (user event),
  // and then PartialBBDisjunction::prepareDisjunction discards the partial tree we saved (issue #103).
  if (static_cast<int>(whichEvent) == kCbcProgressEvent) {
    return CbcEventHandler::CbcAction::noAction;
  }

  if (reachedEnd_ || numLeafNodes_ >= maxNumLeafNodes_) {
    return CbcEventHandler::CbcAction::stop;
  }

  if (whichEvent == CbcEventHandler::treeStatus) {
    // Here we will update statistics for the first node and save the current leaf nodes as currentNodes_
    // Exceptionally, we also catch a case that we incorrectly labeled a node as pruned

    // Update statistics _only_ for the first node
    if (model_->getNodeCount2() == 1) {
      CbcNode* node = model_->tree()->nodePointer(0);
      NodeStatistics currNodeStats;
      setNodeStatistics(currNodeStats, node, model_, stats_, originalLB_, originalUB_, true, foundSolution_);
      stats_.push_back(currNodeStats);
      numNodes_ = 1;

      if (saveFullTree_) {
        // Each integer bound tightened at the root (e.g., by strong branching) gives a complement term in the full tree
        for (int i = 0; i < (int) currNodeStats.changed_var.size(); i++) {
          if (model_->solver()->isInteger(currNodeStats.changed_var[i])) {
            numPrunedNodes_++;
          }
        }
      }

      // If any bounds were changed, let us update the originalLB and originalUB
      const int num_changed_bounds = stats_[0].changed_var.size();
      for (int i = 0; i < num_changed_bounds; i++) {
        if (stats_[0].changed_bound[i] <= 0) {
          originalLB_[stats_[0].changed_var[i]] = stats_[0].changed_value[i];
        } else {
          originalUB_[stats_[0].changed_var[i]] = stats_[0].changed_value[i];
        }
      }
    }

    // Make sure the saved integer-feasible solution is Cbc's incumbent before counting it as a leaf or saving it
    updateIncumbent();

    // With the full tree, find the nodes that Cbc removed from the tree since the last solution event
    if (saveFullTree_) {
      updateCleanedNodes();
    }

    // Save the nodes currently on the tree so we can figure out the parent easily
    numNodesOnTree_ = model_->tree()->size();
    // The best integer feasible solution should be a leaf
    // (also with the full tree, so that the limit counts the same leaves as without it;
    // there the solution is in one of the terms, e.g., a pruned term counted in numPrunedNodes_, so it is not a term of its own)
    numLeafNodes_ = isIntegerSolutionFound();
    for (int i = 0; i < numNodesOnTree_; i++) {
      numLeafNodes_ += model_->tree()->nodePointer(i)->nodeInfo()->numberBranchesLeft();
    }
#ifdef TRACE
    printf("\n## Number nodes on tree: %d. Number leaf nodes: %d. Depth: %d. Node count: %d. ##\n",
        numNodesOnTree_, numLeafNodes_, model_->currentDepth(), model_->getNodeCount2());
#endif

    currentNodes_.clear();
    pruneNode_ = PruneNodeOption::NO;
    foundSolution_ = false;

    // Check if we are done
    // The limit counts the active leaves (and the integer-feasible solution), also with the full tree,
    // so a tree saved in full branches exactly as without it; its pruned and complement terms come on top
    if (numLeafNodes_ >= maxNumLeafNodes_ || model_->getCurrentSeconds() >= maxTime_) {
      // Save information
      // With the full tree, first decide with #saveInformation, as without it, whether the tree stops here
      // (it goes on, e.g., when too few of the children of the active nodes are feasible);
      // if it does, save every leaf of the tree instead
      const int numActiveLeafTerms = numLeafNodes_ - isIntegerSolutionFound(); // before saveInformation decrements numLeafNodes_
      int status = saveInformation();
      if (saveFullTree_ && status == 0 && !unsolvedChildLP_) {
        status = saveInformationWithPrunes(numActiveLeafTerms);
      }
      if (unsolvedChildLP_) {
        // The saved terms are incomplete; stop, and PartialBBDisjunction::prepareDisjunction discards them
        reachedEnd_ = true;
        return CbcEventHandler::CbcAction::stop;
      }
      if (status == 0) {
#ifdef TRACE
      printf(
          "\n## Reached limit (leaf nodes = %d with limit = %d; time = %.2f with limit = %.2f). Exiting. ##\n",
          numLeafNodes_, maxNumLeafNodes_,
          model_->getCurrentSeconds(), maxTime_);
#endif
        reachedEnd_ = true;
        return CbcEventHandler::CbcAction::stop;
      }
    }
    
    // Else save current tree to be used during the node event
    currentNodes_.resize(numNodesOnTree_);
    for (int i = 0; i < numNodesOnTree_; i++) {
      currentNodes_[i] = model_->tree()->nodePointer(i);
    }
    if (!model_->branchingMethod() || !model_->branchingMethod()->chooseMethod()) {
      // So far, when branchingMethod exists and has a chooseMethod, there have been no problems
      // Without those, we may run into a situation in which solver is infeasible during node event
      // but actually the node exists and is added to the tree
      // e.g., with bm23 -47
      if (model_->getNodeCount2() != stats_[stats_.size() - 1].id + 1) {
        // The misplaced node will be in the pruned_stats_ vector
        NodeStatistics stats = pruned_stats_[pruned_stats_.size() - 1];
        pruned_stats_.resize(pruned_stats_.size() - 1); // delete it from pruned_stats_
        const int missed_node_number = stats.id;
        int i; // find where this misplaced node is on the tree
        for (i = 0; i < numNodesOnTree_; i++) {
          const int curr_node_number = currentNodes_[i]->nodeInfo()->nodeNumber();
          if (curr_node_number == missed_node_number) {
            break;
          }
        }
        assert (i < numNodesOnTree_); // make sure we found it

        // Now adjust the stats (need to set variable, branch_index, way, obj, value, lb, ub, bounds)
        stats.obj = currentNodes_[i]->objectiveValue();
        const OsiBranchingObject* branch = currentNodes_[i]->branchingObject();
        stats.branch_index = branch->branchIndex(); // should be 0, but be safe
        stats.value = branch->value();

        // I think this situation is only going to happen on the Cbc side of things
        const CbcBranchingObject* cbc_branch = dynamic_cast<const CbcBranchingObject*>(branch);
        assert(cbc_branch != NULL);
        stats.way = currentNodes_[i]->way(); // if it were the Osi side, way would not be set this way
        stats.variable = cbc_branch->variable();

        const CbcSimpleInteger* obj =
          dynamic_cast<const CbcSimpleInteger*>(branch->originalObject());
        double prevLB = 0., prevUB = 0.;
        if (obj) {
          prevLB = obj->originalLowerBound();
          prevUB = obj->originalUpperBound();
        } else {
          const CbcDynamicPseudoCostBranchingObject* dyn_branch =
            dynamic_cast<const CbcDynamicPseudoCostBranchingObject*>(branch);
          if (dyn_branch && dyn_branch->object()) {
            prevLB = dyn_branch->object()->originalLowerBound();
            prevUB = dyn_branch->object()->originalUpperBound();
          } else {
            error_msg(errorstring, "Cannot access original object.\n");
            writeErrorToLog(errorstring, owner->params.logfile);
            fail(errorstring, true);
          }
        }
        stats.lb = (stats.way > 0) ? std::ceil(branch->value()) : prevLB;
        stats.ub = (stats.way > 0) ? prevUB : std::floor(branch->value());

        // For the bounds, I am not sure the solver is reflecting the node soluton any more... but let's hope
        changedBounds(stats, model_->solver(), originalLB_, originalUB_);

        // Adjust stats vector
        NodeStatistics last_stats = stats_[stats_.size() - 1];
        if (last_stats.id == stats.id) {
          // This means that the parent of the missed node had a branch left
          last_stats.id = stats.id + 1;
          stats_[stats_.size() - 1] = stats;
          stats_.push_back(last_stats);
        } else {
          stats_.push_back(stats);
        }
      } // if (model_->getNodeCount2() != stats_[stats_.size() - 1].id + 1)
    } // if (!model_->branchingMethod() || !model_->branchingMethod()->chooseMethod())
  } // (whichEvent == treeStatus)
  else if (whichEvent == CbcEventHandler::node) {
    // Update statistics after a node has been branched on
    // Deal with child
    // 2020-07-15: child_ is set to newNode in CbcModel, which *may* be NULL, when anyAction == -2 after chooseBranch is called within CbcModel::doOneNode
    child_ = model_->currentNode(); // currently broken in Cbc-2.10, because currentNode_ is set to NULL within chooseNode

    // The pruning decision made in beforeSolution2 is provisional.
    // In CbcModel::chooseBranch, the branching choice is repeated while anyAction == -1
    // (e.g., when strong branching finds a solution and fixes bounds, the node is resolved and branching is chosen again),
    // and a later pass may pick a branching object for a node that an earlier beforeSolution2 event marked as pruned.
    // Cbc's decision is final here: if the node is active and has a branching object, Cbc will branch on it.
    // (Example: misc04 with an 8-term disjunction; see issue #55.)
    if (pruneNode_ != PruneNodeOption::NO && child_ && child_->active() && child_->branchingObject()) {
      pruneNode_ = PruneNodeOption::NO;
    }
    // The solution saved in beforeSolution2 may also not be Cbc's incumbent (see updateIncumbent())
    updateIncumbent();
    if (pruneNode_ == PruneNodeOption::PRUNE_BY_INTEGRALITY && savedSolution_.empty()) {
      // A solution was found during strong branching but it was no better than the cutoff,
      // so the node was pruned because its bound is no better than the cutoff
      pruneNode_ = PruneNodeOption::PRUNE_BY_BOUND;
    }
    // 2017-07-09: Changed from isProvenOptimal because in some cases,
    // we hit an iteration limit during hot starting in OsiChooseVariable.cpp:399
    // Might be good to check dual infeasibility too, but these subproblems
    // should not be unbounded...
    // 2017-07-23: NB: solver_feasible = false may be if child is integer-feasible
    // 2020-08-25: and maybe when child is pruned by bound?
    const bool solver_feasible = !(model_->solver()->isProvenPrimalInfeasible());
#ifdef TRACE
    if (model_->solver()->isProvenDualInfeasible()) {
      error_msg(errorstring, "Did not think that dual infeasibility in the model solver could happen. Check this.\n");
      writeErrorToLog(errorstring, owner->params.logfile);
      fail(errorstring, true);
    }
#endif
    // When a solution is found, newNode is not null, but it has no branching object
    bool solution_found =
        (solver_feasible && (pruneNode_ == PruneNodeOption::NO) &&
        (child_ && child_->numberUnsatisfied() == 0));
    // The node will be pruned if it exists but pruneNode_ > 0 or a solution is found
    const bool prune_node = (pruneNode_ != PruneNodeOption::NO || solution_found);
    // The node may also simply not exist... (when solver is infeasible)
    // I think that everything after !prune_node should be unnecessary... but let us leave it in
    bool will_create_child = solver_feasible && !prune_node && child_ &&
        child_->active() && child_->nodeInfo() && child_->nodeInfo()->parent() &&
        child_->branchingObject();

    if (will_create_child) {
      // I think our assumption right now is that a new child is created with branch index set to zero
      if (child_->branchingObject()->branchIndex() > 0) {
        error_msg(errorstring,
            "Our assumption that a child is created with branch index set to zero is wrong. "
            "Node number 1: %d. Node number 2: %d. Parent index: %d.\n",
            model_->getNodeCount(), model_->getNodeCount2(),
            (child_->nodeInfo()->parent() ? child_->nodeInfo()->parent()->nodeNumber() : -1));
        writeErrorToLog(errorstring, owner->params.logfile);
        fail(errorstring, true);
      }
      NodeStatistics currNodeStats;
      setNodeStatistics(currNodeStats, child_, model_, stats_, originalLB_, originalUB_, true, foundSolution_);
      stats_.push_back(currNodeStats);
      parentInfo_ = child_->nodeInfo()->parent(); // 2020-07-21: same as model_->parentNode()->nodeInfo() in trunk code

      if (saveFullTree_) {
        // Each integer bound tightened at the child beyond its parent's bounds and the parent's branching decision
        // (e.g., by strong branching) gives a complement term in the full tree
        const int p_id = currNodeStats.parent_id;
        if (p_id >= 0 && p_id < (int) stats_.size()) {
          const int p_orig_id = stats_[p_id].orig_id;
          std::vector<int> p_var = stats_[p_orig_id].changed_var;
          std::vector<int> p_bound = stats_[p_orig_id].changed_bound;
          std::vector<double> p_value = stats_[p_orig_id].changed_value;
          p_var.push_back(stats_[p_id].variable);
          p_bound.push_back(stats_[p_id].way <= 0);
          p_value.push_back(stats_[p_id].way <= 0 ? stats_[p_id].ub : stats_[p_id].lb);
          const std::vector<int> idx_diff = findIndicesOfDifference(
              currNodeStats.changed_var, p_var, currNodeStats.changed_bound, p_bound,
              currNodeStats.changed_value, p_value);
          for (const int idx : idx_diff) {
            if (model_->solver()->isInteger(currNodeStats.changed_var[idx])) {
              numPrunedNodes_++;
            }
          }
        }
      }
      if (currNodeStats.number >= numNodes_) {
        numNodes_ = currNodeStats.number + 1;
      }
    } // node is added to the tree
    else {
      // Child will not be created, and parent is not available
      // Though not created, the node number does go up
      // (whether or not the stats id increases)

      // Find parent (node removed from tree)
      int tmpNumNodesOnTree = model_->tree()->size();
      parentInfo_ = NULL;
      int i, j;
      for (i = 0; i < numNodesOnTree_; i++) {
        for (j = 0; j < tmpNumNodesOnTree; j++) {
          if (model_->tree()->nodePointer(j) == currentNodes_[i]) {
            break;
          }
        }
        if (j == tmpNumNodesOnTree) {
          // We found the parent
          parentInfo_ = currentNodes_[i]->nodeInfo();
#ifdef CBC_VERSION_210PLUS
          assert(parentInfo_ == model_->parentNode()->nodeInfo());
#endif
          break;
        }
      } // find the parent

#ifdef TRACE
      if (!parentInfo_) {
        error_msg(errorstring, "Could not find parent node.\n");
        writeErrorToLog(errorstring, owner->params.logfile);
        fail(errorstring, true);
      }
#endif

      // I am not sure we are capturing the situation when newNode is active but branch_ is null
      // This should correspond to the node being integer feasible
      // Perhaps this happens when we do not use strong branching...
      if (solver_feasible && !solution_found && (pruneNode_ == PruneNodeOption::NO) && child_ && child_->active() && child_->branchingObject()) {
        error_msg(errorstring, "We should not get here, I think. Is it an integer-feasible solution? If so, it should be saved.\n");
        writeErrorToLog(errorstring, owner->params.logfile);
        fail(errorstring, true);
      }

      // When !solver_feasible, this may be because it is actually integer-feasible
      // which happens at CbcModel.cpp:14411, during resolve
      // (called from resolve, called from solveWithCuts)
      // (see email to cbc mailing list on 2017-07-28)
      // 2017-08-11: However, it could also be due to truly being infeasible
      // When infeasible, the garbage primal solution might end up being actually integer feasible...
      // E.g., bm23 -2 _after_ cuts
      // 2017-08-23: Might happen that it is truly infeasible, but the integer part is not only integer-feasible,
      // but also actually feasible, as with neos-880324_cleaned -32, so need to check all cols, not just integer objects
      if (pruneNode_ != PruneNodeOption::PRUNE_BY_INTEGRALITY && !solution_found && !solver_feasible) {
        solution_found = true;
        for (int col = 0; col < model_->getNumCols(); col++) {
          const double val = model_->solver()->getColSolution()[col];
          const double lb = model_->solver()->getColLower()[col];
          const double ub = model_->solver()->getColUpper()[col];
          if (lessThanVal(val, lb) || greaterThanVal(val, ub)) {
            solution_found = false;
            break;
          }
          if (originalSolver_->isInteger(col)) {
            const double floor_xk = std::floor(val);
            const double infeasibility = (val - floor_xk < 0.5) ? (val - floor_xk) : (floor_xk + 1 - val);
            if (!isZero(infeasibility, owner->params.get(doubleParam::EPS))) {
              solution_found = false;
              break;
            }
          }
        }
      } // check if a solution found after all, when solver is "infeasible"

      // Ensure the solution is really integer-feasible and not cut off
      double objectiveValue = model_->solver()->getObjValue(); // sometimes this does not have the right value stored
      if (pruneNode_ == PruneNodeOption::PRUNE_BY_INTEGRALITY || (solution_found &&
          !greaterThanVal(objectiveValue, model_->getCutoff() + model_->getCutoffIncrement()))) {
        const double* sol_ptr = (pruneNode_ == PruneNodeOption::PRUNE_BY_INTEGRALITY) ? savedSolution_.data() : model_->solver()->getColSolution();
        std::vector<double> sol;
        sol.reserve(model_->getNumCols() + model_->getNumRows());
        sol.insert(sol.end(), sol_ptr, sol_ptr + model_->getNumCols());
        int error = -1;
        double violation = 0.;
        // Check bounds on variables and integer constraints satisfied
        // Also, deal with some round-off errors with integers
        for (int col_ind = 0; col_ind < model_->getNumCols(); col_ind++) {
          violation = originalSolver_->getColLower()[col_ind] - sol[col_ind];
          if (greaterThanVal(violation, 0.)) {
            error = col_ind;
            break;
          } else if (greaterThanVal(violation, 0., 0.)) {
            sol[col_ind] += violation;
          }
          violation = sol[col_ind] - originalSolver_->getColUpper()[col_ind];
          if (greaterThanVal(violation, 0.)) {
            error = col_ind;
            break;
          } else if (greaterThanVal(violation, 0., 0.)) {
            sol[col_ind] -= violation;
          }
          if (originalSolver_->isInteger(col_ind)) {
            const double val = sol[col_ind];
            const double floor_xk = std::floor(val);
            violation = (val - floor_xk < 0.5) ? val - floor_xk : val - (floor_xk + 1);
            if (!isZero(violation)) {
              error = col_ind;
              violation = std::abs(violation);
              break;
            } else if (!isZero(violation, 0.)) {
              sol[col_ind] -= violation;
            }
          }
        } // check col bounds

        // Check row bounds are satisfied
        // And save slack solution
        for (int row_ind = 0; row_ind < model_->getNumRows() && !error; row_ind++) {
          // We recompute activity due to possibly adjusting the variables above
          const double ref_activity = model_->solver()->getRowActivity()[row_ind];
          const CoinShallowPackedVector& vec = model_->getMatrixByRow()->getVector(row_ind);
          const int size_vec = vec.getNumElements();
          const int* vec_ind = vec.getIndices();
          const double* vec_el = vec.getElements();
          const double activity = dotProduct(size_vec, vec_ind, vec_el, sol.data());
          if (!isVal(activity, ref_activity)) {
            error_msg(errorstring, "Error calculating activity. Activity: %f. Reference activity: %f.\n", activity, ref_activity);
            writeErrorToLog(errorstring, owner->params.logfile);
            fail(errorstring, true);
          }
          double rhs = model_->solver()->getRightHandSide()[row_ind];
          violation = std::abs(rhs - activity);
          sol.push_back(violation);
          const char sense = model_->solver()->getRowSense()[row_ind];
          if (sense == 'G') {
            if (lessThanVal(activity, rhs, owner->params.get(doubleParam::EPS))) {
              error = row_ind + model_->getNumCols();
              break;
            }
          } else if (sense == 'L') {
            if (greaterThanVal(activity, rhs, owner->params.get(doubleParam::EPS))) {
              error = row_ind + model_->getNumCols();
              break;
            }
          } else if (sense == 'E') {
            if (!isVal(activity, rhs, owner->params.get(doubleParam::EPS))) {
              error = row_ind + model_->getNumCols();
              break;
            }
          } else if (sense == 'R') { // ranged ('N' rows have no bounds to check)
            // Need to check upper and lower bounds
            // rhs returns rowupper() in this case
            if (greaterThanVal(activity, rhs, owner->params.get(doubleParam::EPS))) {
              error = row_ind + model_->getNumCols();
              break;
            }
            rhs = model_->solver()->getRowLower()[row_ind];
            if (lessThanVal(activity, rhs, owner->params.get(doubleParam::EPS))) {
              error = row_ind + model_->getNumCols();
              break;
            }
          }
        } // check row bounds

        if (error >= 0) {
          error_msg(errorstring, "An integer-feasible solution was supposedly found, but it is infeasible somehow. Variable: %d. Violation: %f.\n", error, violation);
          writeErrorToLog(errorstring, owner->params.logfile);
          fail(errorstring, true);
        }

        // Save the integer feasible solution if it cannot pruned by bound
        // We're being a little extra safe here by allowing an extra epsilon
        double objOffset = 0.;
        model_->solver()->getDblParam(OsiDblParam::OsiObjOffset, objOffset);
        objectiveValue = dotProduct(sol.data(), model_->getObjCoefficients(), model_->getNumCols()) - objOffset;
        if (pruneNode_ == PruneNodeOption::PRUNE_BY_INTEGRALITY && !isVal(objectiveValue, model_->getObjValue())) {
          error_msg(errorstring, "We are assuming that if pruning by integrality, the objective we calculated should be the same as the objective of the solver.\n");
          writeErrorToLog(errorstring, owner->params.logfile);
          fail(errorstring, true);
        }
        // Code below is wrong, I think (2020-07-21)
        //if (pruneNode_ == PruneNodeOption::PRUNE_BY_INTEGRALITY || (!greaterThanVal(objectiveValue, model_->getCutoff() + model_->getCutoffIncrement()))) {
        //  savedSolution_ = sol;
        //  this->obj_ = objectiveValue;
        //}
      } /* is an integer-feasible solution found? */

      // Also update the infeasible nodes stats
      NodeStatistics prunedNodeStats;
#ifdef CBC_VERSION_210PLUS
      const CbcNode* parent_node = model_->parentNode();
#else
      const CbcNode* parent_node = parentInfo_->owner();
#endif
      if (!parent_node) {
        // 2020-07-21: We will get here, for example, with rlp2_presolved -d 4
        // The owner is the first node in this case, but I am not sure how to get to it
        error_msg(errorstring, "Owner CbcNode of parentInfo_ not found!\n");
        writeErrorToLog(errorstring, owner->params.logfile);
        fail(errorstring, true);
      }

      // If no solution was found, then we are pruning by bound or by infeasibility
      // The issue is that isProvenPrimalInfeasible is not reliable
      // TODO decide by bound or infeasibility

      setPrunedNodeStatistics(prunedNodeStats, parent_node, model_,
          solution_found || pruneNode_ == PruneNodeOption::PRUNE_BY_INTEGRALITY,
          originalLB_, originalUB_, objectiveValue, foundSolution_, pruneNode_);
      if (pruneNode_ != PruneNodeOption::NO && model_->branchingMethod() && model_->branchingMethod()->chooseMethod()) {
        // I think this means something happened during strong branching, usually an integer-feasible solution found
        prunedNodeStats.variable = model_->branchingMethod()->chooseMethod()->bestObjectIndex();
        prunedNodeStats.way = model_->branchingMethod()->chooseMethod()->bestWhichWay();
      }
      pruned_stats_.push_back(prunedNodeStats);
      if (saveFullTree_) {
        numPrunedNodes_++; // a pruned term in the full tree
      }
      if (prunedNodeStats.number >= numNodes_) {
        numNodes_ = prunedNodeStats.number + 1;
      }
    } // node is pruned

    // Update parent if it has branches left
    if (parentInfo_->numberBranchesLeft() > 0) {
      NodeStatistics currNodeStats;
#ifdef CBC_VERSION_210PLUS
      const CbcNode* parent_node = model_->parentNode();
#else
      const CbcNode* parent_node = parentInfo_->owner();
#endif
      setNodeStatistics(currNodeStats, parent_node, model_, stats_,
          originalLB_, originalUB_, will_create_child);
      stats_.push_back(currNodeStats);
    }
  } // (whichEvent == node)
  else if (whichEvent == CbcEventHandler::beforeSolution2) {
    // This event is called from CbcModel::setBestSolution
    //
    // This event may cause newNode to be deleted, so we should remember not to access deleted memory
    // This action (of deleting) is happening in CbcModel.cpp::chooseBranch
    // in the latest Cbc, anyAction is set at ~line 15357:
    //     anyAction = newNode->chooseOsiBranch(this, oldNode, &usefulInfo, branchingState)
    // after which currentNode_ is set to NULL (hence we need the custom parentNode_ code enabled by SAVE_NODE_INFO)
    // and anyAction is set to -2 if feasible != true
    // If the return code is -2, the node will be deleted, so that is what we are trying to catch

    // If the obj value of the new solution (stored at bestSolution()) is < cutoff,
    // the cutoff will be updated and pruning will happen
    // (cutoff = best integer objective value - 0.999 or so;
    // used to cut any nodes with a worse objective value than this cutoff,
    // or integer solutions with worse value)
    foundSolution_ = true;
    child_ = model_->currentNode(); // this can be NULL if we are in a strong branching loop

    if (!child_) {
      // child should exist...
      error_msg(errorstring,
          "child_ reference should not be NULL within beforeSolution2. model_->getNodeCount2() = %d.\n",
          model_->getNodeCount2());
      writeErrorToLog(errorstring, owner->params.logfile);
      fail(errorstring, true);
    }

    double objectiveValue = model_->savedSolutionObjective(0); // eventHandler replaces bestObjective_ temporarily, so we are accessing the solution's objective here
    double cutoff = model_->getCutoff(); // this is the same as the previous bestObjective_
    double cutoffIncrement = model_->getCutoffIncrement();
    double newCutoff = objectiveValue - cutoffIncrement;
    /*
    // Should really be more careful with rounding and such
    // (see CbcModel.cpp:13130: adjust to ``allow for rounding errors'')
    if (cutoffIncrement == 1e-5) {
      saveObjectiveValue = CoinMax(saveObjectiveValue, bestObjective_ - 0.0000001 * std::abs(bestObjective_));
      cutoff = CoinMin(bestObjective_, saveObjectiveValue) - 1.0e-5;
      if (std::abs(cutoff + 1.0e-5 - std::floor(cutoff + 0.5)) < 1.0e-8)
        cutoff -= 2.0e-5;
    }
    */

    if (!model_->solverCharacteristics()->mipFeasible()
        || (model_->problemFeasibility()->feasible(model_, 0) < 0)) {
      pruneNode_ = PruneNodeOption::PRUNE_BY_INFEASIBILITY;
    } // mip infeasible
    else if (child_->objectiveValue() >= model_->getCutoff()) {
      // CbcModel.cpp:15283
      // if (newNode->objectiveValue() >= getCutoff()) { anyAction = -2; }
      pruneNode_ = PruneNodeOption::PRUNE_BY_BOUND;
    } // pruned by objective
    else if (objectiveValue < cutoff && child_->objectiveValue() >= newCutoff) {
      // Check whether the new solution gives a strictly better bound on the objective
      // and whether this new value implies that the new node will be cut off
      // It is when CbcModel.cpp:13115 is true, so that cutoff is updated, then -2 returned at CbcModel.cpp:15283; e.g., bm23 -70
      // 2017-08-11: Can reach here from CbcModel.cpp:16844, e.g., with bm23 -8 after cuts, from CbcNode::chooseOsiBranch finding a feasible solution during strong branching, so solver never gets the good solution (it is only in choose)
      pruneNode_ = PruneNodeOption::PRUNE_BY_INTEGRALITY;
      savedSolution_.assign(model_->bestSolution(), model_->bestSolution() + model_->getNumCols());
      this->obj_ = objectiveValue;
    } // mip feasible
    else if (!child_->branchingObject() && model_->branchingMethod() && model_->branchingMethod()->chooseMethod() && model_->branchingMethod()->chooseMethod()->goodSolution()) {
      // 2020-07-15 #c630ed3:
      // Catch when an integer solution is found through strong branching (goodSolution() exists),
      // causing pruning by integrality (CbcNode::branch_ is not created inside of chooseOsiBranch())
      // but also a split is found in which both sides have dual bound worse than the integer-feasible solution
      // (so we have solved the problem)
      // This occurs in rlp2_presolved -4 for example, with a tree that is
      //       node 0
      //       obj val 14
      //       var 13
      //       /    |
      // node 2    node 1 (will be branched on)
      // obj 19    obj 17
      //           var 9
      //          /    |
      //        both nodes pruned by integrality with value 19 (node 1 is NOT integral)
      pruneNode_ = PruneNodeOption::PRUNE_BY_INTEGRALITY;
      const double* sol = model_->branchingMethod()->chooseMethod()->goodSolution();
      const double objval = model_->branchingMethod()->chooseMethod()->goodObjectiveValue();
      if (objval < cutoff) {
        savedSolution_.assign(sol, sol + model_->getNumCols());
        this->obj_ = objval;
      }
      /*{
        // 2020-08-23 amk:
        //  If no more nodes will be explored, then we will never encounter another treeStatus event
        //  Keep this node in pruned_stats_
        //  but be sure that this is not going to be added twice
        //  TODO: not sure how to capture the fixed variables here
        NodeStatistics prunedNodeStats;
        const CbcNode* parent_node = NULL;
#ifdef CBC_VERSION_210PLUS
        parent_node = model_->parentNode();
#endif
        if (!parent_node) {
          error_msg(errorstring, "Owner CbcNode of child_ not found!\n");
          writeErrorToLog(errorstring, owner->params.logfile);
          exit(1);
        }
        setPrunedNodeStatistics(prunedNodeStats, parent_node, model_,
            true, originalLB_, originalUB_, objectiveValue, foundSolution_);
        prunedNodeStats.variable = model_->branchingMethod()->chooseMethod()->bestObjectIndex();
        prunedNodeStats.way = model_->branchingMethod()->chooseMethod()->bestWhichWay();
        prunedNodeStats.branch_index = 0;
        pruned_stats_.push_back(prunedNodeStats);
      }*/
    } // no branching object; feasible solution found
  } // (whichEvent == beforeSolution2)
#ifdef CBC_VERSION_210PLUS
  else if (whichEvent == CbcEventHandler::generatedCuts) {
    // Maybe we want to generate cuts without exiting branching
    const bool GEN_CUTS_WHILE_BRANCHING = false;
    if (GEN_CUTS_WHILE_BRANCHING) {
      // Temporarily replace the disjunction associated with this event handler
      PartialBBDisjunction* old = this->owner;
      //std::shared_ptr<PartialBBDisjunction> disj = std::make_shared<PartialBBDisjunction>(old);
      PartialBBDisjunction* disj = new PartialBBDisjunction;
      this->owner = disj;
      saveInformation(); // save necessary info from current leaf nodes into disj

      // Generate cuts from current branch-and-bound leaf nodes
      OsiCuts cuts;
      CglVPC gen(old->params);
      gen.setDisjunction(disj, false);
      gen.generateCuts(*model_->solver(), cuts);
      this->numCuts_ += cuts.sizeCuts();
      //OsiCuts* theseCuts = dynamic_cast<OsiCuts*>(model_->getApplicationData());
      void* appData = model_->getApplicationData();
      OsiCuts* theseCuts = static_cast<OsiCuts*>(appData);
      theseCuts->insert(cuts);
      this->cuts_->insert(cuts);

      // Reset everything to as before
      if (disj) {
        delete disj;
      }
      this->owner = old;
    }
  } // (whichEvent == generatedCuts)
#endif
  else if (whichEvent == CbcEventHandler::solution) {
    // A better integer-feasible solution was found; next, Cbc removes from the tree the nodes it cuts off
    // (CbcTree::cleanTree), without a node event for them. With the full tree, their children are pruned terms,
    // so note which nodes are on the tree now; #updateCleanedNodes (at the next tree status event) finds those removed.
    if (saveFullTree_ && model_->tree()) {
      nodesBeforeClean_.clear();
      for (int i = 0; i < model_->tree()->size(); i++) {
        const CbcNode* const node = model_->tree()->nodePointer(i);
        if (node && node->nodeInfo()) {
          nodesBeforeClean_.push_back(std::make_pair(node->nodeInfo()->nodeNumber(), node->nodeInfo()->numberBranchesLeft()));
        }
      }
    }
  } // (whichEvent == solution)
  else if (whichEvent == CbcEventHandler::endSearch) {
    // If we get here,
    // this means that a solution has been found prior to the maximum number of leaf nodes,
    // or perhaps a (time, node, solution) limit has been reached?
    // Desired information has not been saved
#ifdef TRACE
    printf(
        "\n## Reached end of search prematurely with model status %d. Exiting. ##\n",
        model_->status());
#endif
    if (model_->status() == 1) {
      // Should not really get here any more since we are setting time limit to twice the real time limit
      // But if we do, I guess we have to abandon the search
      numNodesOnTree_ = 0;
      numLeafNodes_ = 0;
    } /* max nodes, max sols, or max time */
    else if (model_->status() == 2) {
      // When we are here it is too late to salvage the search, I think
      numNodesOnTree_ = 0;
      numLeafNodes_ = 0;
    } /* difficulties so run was abandoned */
    else {
      assert(model_->status() == 0);
      numNodesOnTree_ = 0;
      numLeafNodes_ = 0;
    }
    reachedEnd_ = true;
  } // (whichEvent == endSearch)

//  printNodeStatistics(stats_);
  return CbcEventHandler::CbcAction::noAction;
} /* VPCEventHandler::event */

SolverInterface* VPCEventHandler::setOriginalSolver(
    const OsiSolverInterface* const copySolver, const bool return_old) {
  SolverInterface* tmp = NULL;
  if (return_old && originalSolver_) {
    tmp = dynamic_cast<SolverInterface*>(originalSolver_->clone());
  }
  try {
    originalSolver_ = dynamic_cast<SolverInterface*>(copySolver->clone());
  } catch (std::exception& e) {
    error_msg(errorstring, "Unable to clone solver as SolverInterface.\n");
    writeErrorToLog(errorstring, owner->params.logfile);
    exit(1);
  }
  this->setOriginalLB(originalSolver_->getNumCols(), originalSolver_->getColLower());
  this->setOriginalUB(originalSolver_->getNumCols(), originalSolver_->getColUpper());
  if (return_old) {
    return tmp;
  } else {
    return NULL;
  }
} /* setOriginalSolver */

void VPCEventHandler::setOriginalLB(const int num_cols, const double* const vec) {
  originalLB_.assign(vec, vec + num_cols);
} /* setOriginalLB */

void VPCEventHandler::setOriginalUB(const int num_cols, const double* const vec) {
  originalUB_.assign(vec, vec + num_cols);
} /* setOriginalUB */

/****************** PROTECTED **********************/

void VPCEventHandler::initialize(const VPCEventHandler* const source) {
  if (source) {
    this->owner = source->owner;
    this->maxNumLeafNodes_ = source->maxNumLeafNodes_;
    this->numCuts_ = source->numCuts_;
    this->maxTime_ = source->maxTime_;
    this->saveFullTree_ = source->saveFullTree_;
    this->numNodesOnTree_ = source->numNodesOnTree_;
    this->numLeafNodes_ = source->numLeafNodes_;
    this->numNodes_ = source->numNodes_;
    this->obj_ = source->obj_;
    this->originalSolver_ = dynamic_cast<SolverInterface*>(source->originalSolver_->clone());
    this->originalLB_ = source->originalLB_;
    this->originalUB_ = source->originalUB_;
    this->stats_ = source->stats_;
    this->pruned_stats_ = source->pruned_stats_;
    this->finalNodeIndices_ = source->finalNodeIndices_;
    this->savedSolution_ = source->savedSolution_;
    this->cuts_ = std::make_unique<OsiCuts>(*source->cuts_);
    // Temporary members
    this->currentNodes_ = source->currentNodes_;
    this->parentInfo_ = source->parentInfo_;
    this->child_ = source->child_;
    this->pruneNode_ = source->pruneNode_;
    this->reachedEnd_ = source->reachedEnd_;
    this->foundSolution_ = source->foundSolution_;
    this->unsolvedChildLP_ = source->unsolvedChildLP_;
    this->numPrunedNodes_ = source->numPrunedNodes_;
    this->checked_nodes_ = source->checked_nodes_;
    this->sorted_nodes_ = source->sorted_nodes_;
    this->nodesBeforeClean_ = source->nodesBeforeClean_;
    this->cleanedNodes_ = source->cleanedNodes_;
  } else {
    this->owner = NULL;
    this->maxNumLeafNodes_ = 0;
    this->numCuts_ = 0;
    this->maxTime_ = 0;
    this->saveFullTree_ = false;
    this->numNodesOnTree_ = 0;
    this->numLeafNodes_ = 0;
    this->numNodes_ = 0;
    this->obj_ = std::numeric_limits<double>::max();
    this->originalSolver_ = NULL;
    this->originalLB_.resize(0);
    this->originalUB_.resize(0);
    this->stats_.resize(0);
    this->pruned_stats_.resize(0);
    this->finalNodeIndices_.resize(0);
    this->savedSolution_.resize(0);
    this->cuts_ = std::make_unique<OsiCuts>();
    // Temporary members
    this->currentNodes_.resize(0);
    this->parentInfo_ = NULL;
    this->child_ = NULL;
    this->pruneNode_ = PruneNodeOption::NO;
    this->reachedEnd_ = false;
    this->foundSolution_ = false;
    this->unsolvedChildLP_ = false;
    this->numPrunedNodes_ = 0;
    this->checked_nodes_.clear();
    this->sorted_nodes_.clear();
    this->nodesBeforeClean_.clear();
    this->cleanedNodes_.clear();
  }
} /* initialize */

/**
 * @return Returns index of the term in the #owner->terms_ vector if the
 *  disjunctive term was set up successfully.
*/
int VPCEventHandler::setupDisjunctiveTermFromStats(
    const int orig_node_id, ///< node id in #stats_ vector
    const int branching_variable, ///< variable that we branch on to get to term
    const int branching_way, ///< direction of branching (0 = down, 1 = up)
    const double branching_value, ///< value that branching variable's bound is set to
    const int parent_num_changed_bounds,
    const std::vector<std::vector<int> >& parentTermIndices,
    const std::vector<std::vector<double> >& parentTermCoeff,
    const std::vector<double>& parentTermRHS,
    SolverInterface* const tmpSolver ///< solver to use to get objective value + basis
) {
  const int ind[] = {branching_variable};
  const double coeff[] = {(branching_way <= 0) ? -1. : 1.};
  const double rhs = coeff[0] * branching_value;
  Disjunction::setCgsName(this->owner->name, 1, ind, coeff, rhs);
  if (parent_num_changed_bounds > 0) {
    Disjunction::setCgsName(this->owner->name, parent_num_changed_bounds,
        parentTermIndices, parentTermCoeff, parentTermRHS, true);
  }

  const bool USE_SOLVER_BASIS = tmpSolver != NULL && checkSolverOptimality(tmpSolver, true);

  DisjunctiveTerm term;
  if (USE_SOLVER_BASIS) {
#ifdef USE_COIN
    enableFactorization(tmpSolver, owner->params.get(doubleParam::EPS)); // this may change the solution slightly
    term.basis = dynamic_cast<CoinWarmStartBasis*>(tmpSolver->getWarmStart());
#endif
    term.obj = tmpSolver->getObjValue();
    term.is_feasible = true;
  } else {
    term.obj = stats_[orig_node_id].obj; // will be inaccurate
    term.basis = NULL;
  }
  
  // Updated variables changed at parent, if parent having orig_node_id is not root (those changes are in common_changed_var)
  if (orig_node_id != 0) {
    term.changed_var = stats_[orig_node_id].changed_var;
    term.changed_bound = stats_[orig_node_id].changed_bound;
    term.changed_value = stats_[orig_node_id].changed_value;
  }
  term.changed_var.push_back(branching_variable);
  term.changed_bound.push_back(branching_way == 1 ? 0 : 1);
  term.changed_value.push_back(branching_value);
  owner->terms.push_back(term);
  this->owner->num_terms++;

  return owner->terms.size() - 1;
} /* setupDisjunctiveTermFromStats */

bool VPCEventHandler::setupDisjunctiveTerm(
    const int orig_node_id, ///< node id in #stats_ vector
    const int branching_variable, ///< variable that we branch on to get to term
    const int branching_way, ///< direction of branching (0 = down, 1 = up)
    const double branching_value, ///< value that branching variable's bound is set to
    const int parent_num_changed_bounds,
    const std::vector<std::vector<int> >& parentTermIndices,
    const std::vector<std::vector<double> >& parentTermCoeff,
    const std::vector<double>& parentTermRHS,
    const SolverInterface* const tmpSolverBase ///< solver of parent node (if available)
) {
  SolverInterface* tmpSolver = NULL;
  
  if (tmpSolverBase) {
    tmpSolver = dynamic_cast<SolverInterface*>(tmpSolverBase->clone());
    if (branching_way <= 0)
      tmpSolver->setColUpper(branching_variable, branching_value);
    else
      tmpSolver->setColLower(branching_variable, branching_value);
    //tmpSolver->addRow(1, ind, coeff, rhs, tmpSolver->getInfinity());
    tmpSolver->resolve();
  }
  const bool isFeasible = tmpSolver != NULL && checkSolverOptimality(tmpSolver, true);
  if (tmpSolver != NULL && !isFeasible && !tmpSolver->isProvenPrimalInfeasible()) {
    // Treating this child as infeasible would drop it from the disjunction, and the cuts might not be valid for it.
    // Flag it instead: the caller stops saving terms, and PartialBBDisjunction::prepareDisjunction
    // discards the disjunction, so no cuts are generated from it.
    warning_msg(warnstring,
        "LP of the child of node %d with branching variable %d, branching way %d, and branching value %f is neither optimal nor primal infeasible. "
        "No cuts will be generated from this partial branch-and-bound tree.\n",
        orig_node_id, branching_variable, branching_way, branching_value);
    this->unsolvedChildLP_ = true;
    delete tmpSolver;
    return false;
  }

  if (isFeasible) {
    const int term_ind = setupDisjunctiveTermFromStats(orig_node_id, branching_variable,
        branching_way, branching_value, parent_num_changed_bounds,
        parentTermIndices, parentTermCoeff, parentTermRHS,
        isFeasible ? tmpSolver : NULL);

    if (term_ind < 0) {
      // Return error that term could not be set up
      error_msg(errorstring,
          "Term was not correctly set up for node %d with branching variable %d, branching way %d, and branching value %f.\n",
          orig_node_id, branching_variable, branching_way, branching_value);
      writeErrorToLog(errorstring, owner->params.logfile);
      fail(errorstring, true);
    }
        
    DisjunctiveTerm& term = owner->terms[term_ind];

    // Update the root node information
    // First, identify if this node is on the down or up part of the root split
    // curr_stats[0].way tells us which is the first child of the root node
    // The other node with 0 as a parent is therefore the second child
    bool is_down = false, is_up = false;
    int curr_id = orig_node_id;
    const int way = stats_[0].way;
    while (!is_down && !is_up) {
      if (stats_[curr_id].parent_id == -1) {
        if (curr_id == 0) { // check if this is the first child of the root
          if (way <= 0)
            is_down = true;
          else
            is_up = true;
        } else { // if not the first child, then it is the second child
          if (way <= 0)
            is_up = true;
          else
            is_down = true;
        }
      } else {
        curr_id = stats_[curr_id].parent_id;
      }
    }
    // Now update the bound if possible
    double& bound = is_down ? this->owner->root.boundD : this->owner->root.boundU;
    if (lessThanVal(term.obj, bound)) {
      bound = term.obj;
    }
  } else {
    this->numLeafNodes_--;
  }
  if (tmpSolver)
    delete tmpSolver;
  return isFeasible;
} /* setupDisjunctiveTerm */

/** 
 * Reset before saveInformation
 */
/**
 * @details The solution saved during the beforeSolution2 event is not necessarily Cbc's incumbent:
 * Cbc validates a solution only after calling the event handler (CbcModel::setBestSolution) and may reject it,
 * and a better solution may be found later (e.g., in a later strong branching pass at the same node)
 * without the handler saving it.
 * Cbc prunes nodes against its incumbent, so that is the solution that must be a term of the disjunction;
 * otherwise, the cuts may remove the incumbent (and any other solution in the pruned nodes that is better than the saved one).
 *
 * Must not be called from beforeSolution1/beforeSolution2: during those events,
 * CbcModel::dealWithEventHandler temporarily puts the candidate solution in place of the incumbent.
 */
void VPCEventHandler::updateIncumbent() {
  const double* best_sol = model_->bestSolution();
  if (!best_sol) {
    return;
  }
  // obj_ is in Cbc's internal (minimization) form, as is bestObjective_ = getObjValue() * objective sense
  const double best_obj = model_->getObjValue() * model_->solver()->getObjSense();
  if (best_obj >= 1e50) {
    return;
  }
  if (savedSolution_.empty() || lessThanVal(best_obj, this->obj_)) {
    if (!savedSolution_.empty()) {
      warning_msg(warnstring, "Replacing saved integer-feasible solution (objective %.10g) with Cbc's incumbent (objective %.10g).\n", this->obj_, best_obj);
    }
    savedSolution_.assign(best_sol, best_sol + model_->getNumCols());
    this->obj_ = best_obj;
  }
} /* updateIncumbent */

void VPCEventHandler::clearInformation() {
  owner->setupAsNew();
  checked_nodes_.clear();
  sorted_nodes_.clear();
} /* clearInformation */

/**
 * @details Whether \p solver stopped on a time or iteration limit (rather than, e.g., on numerical trouble).
 * For Clp, isIterationLimitReached() is false for a stop on time (status 3, secondary status 9), so check the status itself.
 * A dual objective limit stop (status 1, secondary status 1) or any other status is not treated as a limit stop.
 *
 * @param[out] onTime Whether the stop was on time
 */
static bool lpStoppedOnLimit(const OsiSolverInterface* const solver, bool& onTime) {
  bool stoppedOnLimit = solver->isIterationLimitReached();
  onTime = false;
#ifdef USE_CLP
  const OsiClpSolverInterface* const clpsolver = dynamic_cast<const OsiClpSolverInterface*>(solver);
  if (clpsolver && clpsolver->getModelPtr()->status() == 3) {
    stoppedOnLimit = true;
    onTime = (clpsolver->getModelPtr()->secondaryStatus() == 9);
  }
#endif
  return stoppedOnLimit;
} /* lpStoppedOnLimit */

/**
 * @details Called when the re-solve of a parent node's LP in #saveInformation is not proven optimal.
 * The re-solve runs on a clone of #originalSolver_ with the run's Clp time limit (TIMELIMIT),
 * so with a tight time limit it can stop on time (Clp status 3, secondary status 9) or on an iteration limit.
 * The parent LP is feasible (it is a node of the tree), so such a stop is not an error:
 * as for a child LP that stops without a proof (see #setupDisjunctiveTerm), set #unsolvedChildLP_,
 * so that the tree stops and PartialBBDisjunction::prepareDisjunction discards its terms
 * (CglVPC then reports TIME_LIMIT_EXIT if the time is up).
 * A dual objective limit stop (status 1, secondary status 1) or any other status is not treated as a limit stop.
 *
 * @return true if the solve stopped on a time or iteration limit (and #unsolvedChildLP_ is now set), false otherwise
 */
bool VPCEventHandler::stopOnParentLPLimit(const SolverInterface* const solver, const int tmp_ind, const int node_id) {
  bool stoppedOnTime = false;
  if (!lpStoppedOnLimit(solver, stoppedOnTime)) {
    return false;
  }
  warning_msg(warnstring,
      "LP of parent node %d/%d (node id %d) stopped on %s limit when re-solved. "
      "No cuts will be generated from this partial branch-and-bound tree.\n",
      tmp_ind + 1, this->numNodesOnTree_, node_id, stoppedOnTime ? "the time" : "an iteration");
  this->unsolvedChildLP_ = true;
  return true;
} /* stopOnParentLPLimit */

/**
 * Save all relevant information before it gets deleted by BB finishing
 *
 * @return status: 0 if everything is okay, otherwise 1 (e.g., if all but one of the terms is infeasible)
 */
int VPCEventHandler::saveInformation() {
  int status = 0;
  const bool hitTimeLimit = model_->getCurrentSeconds() >= maxTime_;
  const bool hitHardNodeLimit = false;
  //const bool hitHardNodeLimit = model_->getNodeCount2() > maxNumLeafNodes_ * 10;

  clearInformation();
  this->owner->data.num_nodes_on_tree = this->getNumNodesOnTree();
  this->owner->data.num_partial_bb_nodes = model_->getNodeCount(); // save number of nodes looked at
  this->owner->data.num_pruned_nodes = this->getPrunedStatsVector().size() - this->isIntegerSolutionFound();
  this->owner->data.num_fixed_vars = model_->strongInfo()[1]; // number fixed during b&b

  // Save variables with bounds that were changed at the root
  const int num_stats = this->stats_.size();
  if (num_stats > 0) {
    this->owner->common_changed_bound = this->stats_[0].changed_bound;
    this->owner->common_changed_value = this->stats_[0].changed_value;
    this->owner->common_changed_var = this->stats_[0].changed_var;
    this->owner->root_obj = this->stats_[0].obj;
    this->owner->root.var = this->stats_[0].variable;
    this->owner->root.val = this->stats_[0].value;
  }

  // If an integer solution was found, save it
  if (isIntegerSolutionFound()) {
    // 2017-08-11: Only one integer-feasible solution needs to be kept (the best one),
    // So we drop old code that would prune integer feasible solutions that are above cutoff
    this->owner->num_terms++;
    this->owner->integer_sol = savedSolution_;
    std::string feasname = "feasSol0";
    Disjunction::setCgsName(this->owner->name, feasname);
  }

  this->owner->terms.reserve(2 * numNodesOnTree_);

  // Set up original basis including bounds changed at root
  CoinWarmStartBasis* original_basis = dynamic_cast<CoinWarmStartBasis*>(originalSolver_->getWarmStart());

  // For each node on the tree, use the warm start basis and branching directions to save the disjunctive node
  for (int tmp_ind = 0; tmp_ind < numNodesOnTree_; tmp_ind++) {
    // Exit early if needed
    if (!hitTimeLimit && !hitHardNodeLimit 
        && (this->owner->num_terms + 2 * (numNodesOnTree_ - tmp_ind) <= 0.5 * maxNumLeafNodes_)) {
      status = 1;
      break;
    }

    CoinWarmStartBasis* parent_basis = dynamic_cast<CoinWarmStartBasis*>(original_basis->clone());
    CbcNode* node = model_->tree()->nodePointer(tmp_ind);
    CbcNodeInfo* nodeInfo = node->nodeInfo();
    nodeInfo->buildRowBasis(*parent_basis);
    finalNodeIndices_.push_back(stats_[nodeInfo->nodeNumber()].id);

    const int node_id = stats_[nodeInfo->nodeNumber()].id;
    const int orig_node_id = stats_[node_id].orig_id;

    SolverInterface* tmpSolverBase =
        dynamic_cast<SolverInterface*>(originalSolver_->clone());
    setLPSolverParameters(tmpSolverBase, owner->params.get(VERBOSITY), owner->params.get(TIMELIMIT));
//    tmpSolverBase->disableFactorization(); // seg fault

    // Change bounds in the solver
    // First the root node bounds
    const int init_num_changed_bounds = this->owner->common_changed_var.size();
    for (int i = 0; i < init_num_changed_bounds; i++) {
      const int col = this->owner->common_changed_var[i];
      const double val = this->owner->common_changed_value[i];
      if (this->owner->common_changed_bound[i] <= 0) {
        tmpSolverBase->setColLower(col, val);
      } else {
        tmpSolverBase->setColUpper(col, val);
      }
    }

    // Collect and apply the parent changed node bounds
    const int parent_num_changed_bounds =
        (orig_node_id == 0) ? 0 : stats_[orig_node_id].changed_var.size();
    std::vector < std::vector<int> > parentTermIndices(parent_num_changed_bounds);
    std::vector < std::vector<double> > parentTermCoeff(parent_num_changed_bounds);
    std::vector<double> parentTermRHS(parent_num_changed_bounds);
    for (int i = 0; i < parent_num_changed_bounds; i++) {
      const int col = stats_[orig_node_id].changed_var[i];
      const double coeff = (stats_[orig_node_id].changed_bound[i] <= 0) ? 1. : -1.;
      const double val = stats_[orig_node_id].changed_value[i];
      parentTermIndices[i].resize(1, col);
      parentTermCoeff[i].resize(1, coeff);
      parentTermRHS[i] = coeff * val;
      if (stats_[orig_node_id].changed_bound[i] <= 0) {
        tmpSolverBase->setColLower(col, val);
      } else {
        tmpSolverBase->setColUpper(col, val);
      }
    }

    // Set the parent node warm start
    if (!(tmpSolverBase->setWarmStart(parent_basis))) {
      error_msg(errorstring,
          "Warm start information not accepted for parent node %d.\n", tmp_ind);
      writeErrorToLog(errorstring, owner->params.logfile);
      fail(errorstring, true);
    }

    // Resolve
#ifdef TRACE
    printf("\n## Solving for parent node %d/%d. ##\n", tmp_ind + 1, numNodesOnTree_);
#endif
    // Warm-started resolve (dual simplex) first, as before 8d55559: initialSolve (primal simplex)
    // from the same basis can land on a different optimal basis among alternative optima, which
    // changes every term's point-ray collection
    // (e.g., gmu-35-40_presolved -d32 and neos-1330346_presolved -d8 lost all their VPCs; issue #162).
    // Fall back to initialSolve from the parent basis only if the resolve does not give an optimal solution;
    // resolve overwrites the stored basis, so set the parent basis again first.
    tmpSolverBase->resolve();
    if (!checkSolverOptimality(tmpSolverBase, false)) {
      tmpSolverBase->setWarmStart(parent_basis);
      tmpSolverBase->initialSolve();
    }
    if (!checkSolverOptimality(tmpSolverBase, false)) {
      if (stopOnParentLPLimit(tmpSolverBase, tmp_ind, node_id)) {
        delete tmpSolverBase;
        delete parent_basis;
        break;
      }
      error_msg(errorstring, "Solver tmpSolverBase not proven optimal for node %d.\n",
          node_id);
      writeErrorToLog(errorstring, owner->params.logfile);
      fail(errorstring, true);
    }
#ifdef USE_CLP
    { // Try to check if secondary solver status is != 0
      bool stopped = false;
      try {
        OsiClpSolverInterface* clpsolver = dynamic_cast<OsiClpSolverInterface*>(tmpSolverBase);
        const int secondaryStatus = clpsolver->getModelPtr()->secondaryStatus();
        if (secondaryStatus != 0) {
          tmpSolverBase->initialSolve();
          if (!checkSolverOptimality(tmpSolverBase, false)) {
            if (stopOnParentLPLimit(tmpSolverBase, tmp_ind, node_id)) {
              stopped = true;
            } else {
              error_msg(errorstring, "After initialSolve, solver tmpSolverBase not proven optimal for node %d.\n",
                  node_id);
              writeErrorToLog(errorstring, owner->params.logfile);
              fail(errorstring, true);
            }
          }
        }
      } catch (const VPCError&) {
        throw; // the error above, not a failed cast
      } catch (std::exception& e) {
       // Disregard
      }
      if (stopped) {
        delete tmpSolverBase;
        delete parent_basis;
        break;
      }
    }
#endif
    // Sometimes we run into a few issues getting the "right" value
    const double diffeps = owner->params.get(doubleConst::DIFFEPS);
    double ratio = objectiveMismatchRatio(tmpSolverBase->getObjValue(), stats_[node_id].obj, diffeps);
    if (greaterThanVal(ratio, 1.03)) {
      tmpSolverBase->resolve();
      ratio = objectiveMismatchRatio(tmpSolverBase->getObjValue(), stats_[node_id].obj, diffeps);
    }

#ifdef TRACE
    double curr_nb_obj_val = tmpSolverBase->getObjValue() - originalSolver_->getObjValue();
    printf("DEBUG: Node: %d .......... Obj val: %.3f .......... NB obj val: %.3f\n", node_id,
        tmpSolverBase->getObjValue(), curr_nb_obj_val);
    printNodeStatistics(stats_[node_id], true);
#endif
    if (!isVal(tmpSolverBase->getObjValue(), stats_[node_id].obj,
        owner->params.get(doubleConst::DIFFEPS))) {
#ifdef TRACE
      std::string commonName;
      Disjunction::setCgsName(commonName, parent_num_changed_bounds, parentTermIndices,
          parentTermCoeff, parentTermRHS, false);
      printf("Bounds changed: %s.\n", commonName.c_str());
#endif
      // Allow it to be up to 3% off without causing an error
#ifdef EXIT_ON_OBJECTIVE_MISMATCH
      if (greaterThanVal(ratio, 1.03)) {
        error_msg(errorstring,
            "Objective at parent node %d/%d (node id %d) is incorrect. During BB, it was %s, now it is %s.\n",
            tmp_ind + 1, this->numNodesOnTree_, node_id,
            stringValue(stats_[node_id].obj, "%1.3f").c_str(),
            stringValue(tmpSolverBase->getObjValue(), "%1.3f").c_str());
        writeErrorToLog(errorstring, owner->params.logfile);
        fail(errorstring, true);
      } else
#endif // EXIT_ON_OBJECTIVE_MISMATCH
      {
        if (owner->params.get(intParam::VERBOSITY) > 0) { warning_msg(warnstring,
            "Objective at parent node %d/%d (node id %d) is somewhat incorrect. During BB, it was %s, now it is %s.\n",
            tmp_ind + 1, this->numNodesOnTree_, node_id,
            stringValue(stats_[node_id].obj, "%1.3f").c_str(),
            stringValue(tmpSolverBase->getObjValue(), "%1.3f").c_str()); }
      }
    } // check that the parent node objective matches

    // Now we check the branch or branches left for this node
    bool hasFeasibleChild = false;
    const int branching_index = stats_[node_id].branch_index;
    const int branching_variable = stats_[node_id].variable;
    int branching_way = stats_[node_id].way;
    double branching_value = (branching_way <= 0) ? stats_[node_id].ub : stats_[node_id].lb;

#ifdef TRACE
    printf("\n## Solving first child of parent %d/%d for term %d. ##\n",
        tmp_ind + 1, this->numNodesOnTree_, this->owner->num_terms);
#endif
    hasFeasibleChild = setupDisjunctiveTerm(orig_node_id,
        branching_variable, branching_way, branching_value, parent_num_changed_bounds,
        parentTermIndices, parentTermCoeff, parentTermRHS, tmpSolverBase);
    if (this->unsolvedChildLP_) {
      delete tmpSolverBase;
      delete parent_basis;
      break;
    }

    // Check if we exit early
    if (!hitTimeLimit && !hitHardNodeLimit 
        && (this->owner->num_terms + 2 * (numNodesOnTree_ - tmp_ind) - 1 <= 0.5 * maxNumLeafNodes_)) {
      status = 1;
    }

    if (status == 0 && branching_index == 0) { // should we compute a second branch?
#ifdef TRACE
      printf("\n## Solving second child of parent %d/%d for term %d. ##\n",
          tmp_ind + 1, this->numNodesOnTree_, this->owner->num_terms);
#endif
      branching_way = (stats_[node_id].way <= 0) ? 1 : 0;
      branching_value =
          (branching_way <= 0) ? branching_value - 1 : branching_value + 1;
      const bool childIsFeasible = setupDisjunctiveTerm(orig_node_id,
              branching_variable, branching_way, branching_value, parent_num_changed_bounds,
              parentTermIndices, parentTermCoeff, parentTermRHS, tmpSolverBase);
      hasFeasibleChild = hasFeasibleChild || childIsFeasible;
    } // end second branch computation
    if (this->unsolvedChildLP_) {
      delete tmpSolverBase;
      delete parent_basis;
      break;
    }

    if (hasFeasibleChild) {
      if (stats_[node_id].depth + 1 < owner->data.min_node_depth) {
        owner->data.min_node_depth = stats_[node_id].depth + 1;
      }
      if (stats_[node_id].depth + 1 > owner->data.max_node_depth) {
        owner->data.max_node_depth = stats_[node_id].depth + 1;
      }
    }

    if (tmpSolverBase)
      delete tmpSolverBase;
    if (parent_basis)
      delete parent_basis;
  } // loop over num nodes on tree // DONE

  if (original_basis) {
    delete original_basis;
  }

  //// Add disjunctive terms for the pruned nodes
  //const int num_pruned = pruned_stats_.size();
  //for (int i = 0; i < num_pruned; i++) {
  //  // For each pruned node, trace its path from the root using the stats_ vector to identify the set of bounds that were changed
  //  // Then, set up the disjunctive term
  //  const int node_id = pruned_stats_[i].id;
  //}

  if (this->unsolvedChildLP_) {
    // The terms saved so far are incomplete; event() stops the tree and PartialBBDisjunction::prepareDisjunction discards them
    return 1;
  }

  // If number of real (feasible) terms is too few, we should keep going, unless we have been branching for too long
  if (status == 0 && !hitTimeLimit && !hitHardNodeLimit && this->owner->num_terms <= 0.5 * maxNumLeafNodes_) {
    status = 1;
#ifdef TRACE
      warning_msg(warnstring,
          "Save information exiting with status %d because number of feasible terms is calulated to be %d "
          "(whereas requested was %d).#\n",
          status, this->owner->num_terms, maxNumLeafNodes_);
  #endif
  }
  return status;
} /* saveInformation */

/**
 * @details Ported from spkelle2/vpc (theme A: 3b6c131, 765904a, c05a931, 1531bee, and later fixes).
 *
 * A partial tree saved this way is a disjunction whose terms are all the leaves of a full binary tree:
 *   - "leaf": a child of a node that is still active (as in #saveInformation),
 *   - "pruned": a node pruned during the tree (by bound, infeasibility, or integrality),
 *   - "complement": the other side of a bound tightened at a node (e.g., by strong branching),
 *     beyond the node's branching decision; the root's tightened bounds give complement terms too.
 * Each term's changed_var / changed_bound / changed_value lists its decisions from the root in the order they were made,
 * and nothing is common to all terms (Disjunction::common_changed_var etc. stay empty),
 * so the terms cover every integer-feasible point of the original problem and can be re-solved on a changed problem.
 * Bounds tightened on continuous variables are dropped (a term must be defined by integer variable bounds).
 *
 * Every term is solved on the original LP with its bounds: an optimal term is feasible, a proven infeasible term is kept
 * with is_feasible = false (and counted in Disjunction::num_infeasible_terms), and a term whose LP stops without a proof
 * (a time or iteration limit, or numerical trouble) ends the saving: #unsolvedChildLP_ is set and
 * PartialBBDisjunction::prepareDisjunction discards the disjunction (no cuts from it, the run goes on).
 * The same happens when TIMELIMIT is reached while the terms are saved.
 * Each term also gets basis_extended, its optimal basis with the term's bounds added as rows (a warm start for reuse).
 *
 * The tree stops at the same point as without the full tree (event() calls this only after #saveInformation returned 0):
 * the leaf limit (-d) counts the active leaves only, and the pruned and complement terms come on top of them.
 * A line with the number of each kind of term, and the total, is printed after the terms are saved.
 *
 * @param numActiveLeafTerms Number of children of the active nodes (the "leaf" terms to expect), as counted for the limit
 *   (without the integer-feasible solution, which is in one of the terms, not a term of its own)
 * @return 0 when the terms were saved (or saving stopped; then #unsolvedChildLP_ is set). The tree always stops after this.
 */
int VPCEventHandler::saveInformationWithPrunes(const int numActiveLeafTerms) {
  // Drop what #saveInformation saved (it decided that the tree stops here); clearInformation also reinitializes the root
  clearInformation();
  finalNodeIndices_.clear();
  this->owner->data.num_nodes_on_tree = this->getNumNodesOnTree();
  this->owner->data.num_partial_bb_nodes = model_->getNodeCount(); // save number of nodes looked at
  // Pruned by bound, infeasibility, or integrality when processed, or removed from the tree by a better solution
  this->owner->data.num_pruned_nodes = this->getPrunedStatsVector().size() + cleanedNodes_.size();
  this->owner->data.num_cleaned_nodes = cleanedNodes_.size();
  this->owner->data.num_fixed_vars = model_->strongInfo()[1]; // number fixed during b&b

  // Terms only change bounds of integer variables
  removeContinuousVariableTightenedBounds(stats_);
  removeContinuousVariableTightenedBounds(pruned_stats_);

  // The bounds changed at the root are not saved as common to all terms: each term starts with them,
  // and their other sides are complement terms
  std::vector<int> common_var, common_bound;
  std::vector<double> common_value;
  if (!this->stats_.empty()) {
    common_var = this->stats_[0].changed_var;
    common_bound = this->stats_[0].changed_bound;
    common_value = this->stats_[0].changed_value;
    this->owner->root_obj = this->stats_[0].obj;
    this->owner->root.var = this->stats_[0].variable;
    this->owner->root.val = this->stats_[0].value;
  }

  // The LP relaxation of the original problem (the extended solver of each term adds rows to it)
  std::unique_ptr<SolverInterface> tmpSolverRoot(dynamic_cast<SolverInterface*>(originalSolver_->clone()));
  setLPSolverParameters(tmpSolverRoot.get(), owner->params.get(VERBOSITY), owner->params.get(TIMELIMIT));
  std::unique_ptr<CoinWarmStartBasis> original_basis(dynamic_cast<CoinWarmStartBasis*>(originalSolver_->getWarmStart()));
  if (!setWarmStartAndResolve(tmpSolverRoot.get(), original_basis.get(), -1, 0, "root")) {
    return 0;
  }

  // Complement terms for the bounds tightened at the root
  createStrongBranchingTerms(common_var, common_bound, common_value, tmpSolverRoot.get(), tmpSolverRoot.get());

  // Pruned terms (and the complement terms on the way to them)
  // For each pruned node, rebuild its bounds from its parent's, since the parent's basis may be gone
  for (int tmp_ind = 0; !unsolvedChildLP_ && tmp_ind < (int) pruned_stats_.size(); tmp_ind++) {
    std::unique_ptr<SolverInterface> tmpSolverPruned(dynamic_cast<SolverInterface*>(originalSolver_->clone()));
    setLPSolverParameters(tmpSolverPruned.get(), owner->params.get(VERBOSITY), owner->params.get(TIMELIMIT));
    if (!tmpSolverPruned->setWarmStart(original_basis.get())) {
      error_msg(errorstring, "Warm start information not accepted for the root while saving the full tree.\n");
      writeErrorToLog(errorstring, owner->params.logfile);
      fail(errorstring, true);
    }
    for (int i = 0; i < (int) common_var.size(); i++) {
      addVarBound(tmpSolverPruned.get(), common_var[i], common_bound[i], common_value[i]);
    }

    const int node_id = pruned_stats_[tmp_ind].parent_id;
    verify(0 <= node_id && node_id < (int) stats_.size(),
        "saveInformationWithPrunes: the parent of pruned node " + std::to_string(tmp_ind) + " is not in the tree statistics.");
    const int orig_node_id = stats_[node_id].orig_id;
    const int branching_variable = stats_[node_id].variable;
    const int branching_way = (stats_[node_id].way == 1);
    const double branching_value = (branching_way <= 0) ? stats_[node_id].ub : stats_[node_id].lb;

    // Order the decisions leading to the parent, and create the complement terms on the way from the root
    sortBranchingDecisions(node_id);
    recursivelyCreateStrongBranchingTerms(node_id, common_var, common_bound,
        common_value, tmpSolverPruned.get(), tmpSolverRoot.get());
    if (unsolvedChildLP_) {
      break;
    }

    // Apply the parent's bounds
    const int curr_num_changed_bounds = (orig_node_id == 0) ? 0 : stats_[orig_node_id].changed_var.size();
    std::vector<int> term_var = common_var, term_bound = common_bound;
    std::vector<double> term_value = common_value;
    for (int i = 0; i < curr_num_changed_bounds; i++) {
      addVarBound(tmpSolverPruned.get(), stats_[orig_node_id].changed_var[i],
          stats_[orig_node_id].changed_bound[i], stats_[orig_node_id].changed_value[i],
          term_var, term_bound, term_value);
    }

    setupDisjunctiveTerm(tmpSolverPruned.get(), term_var, term_bound, term_value,
        branching_variable, branching_way == 1 ? 0 : 1, branching_value, "pruned", tmpSolverRoot.get());
  } // loop over pruned nodes

  // The best integer-feasible solution found is in a pruned term, so it is not a separate term here (unlike in saveInformation);
  // it is still kept, e.g., for the bound on the optimal value
  if (!unsolvedChildLP_ && isIntegerSolutionFound()) {
    this->owner->integer_sol = savedSolution_;
  }

  // Leaf terms: for each node on the tree, use the warm start basis and branching directions
  // to create the term(s) for its child(ren), and the complement terms on the way from the root
  for (int tmp_ind = 0; !unsolvedChildLP_ && tmp_ind < numNodesOnTree_; tmp_ind++) {
    // This node's final basis
    std::unique_ptr<CoinWarmStartBasis> parent_basis(dynamic_cast<CoinWarmStartBasis*>(original_basis->clone()));
    CbcNode* node = model_->tree()->nodePointer(tmp_ind);
    CbcNodeInfo* nodeInfo = node->nodeInfo();
    nodeInfo->buildRowBasis(*parent_basis);
    finalNodeIndices_.push_back(stats_[nodeInfo->nodeNumber()].id);

    // node_id is the node's latest record; orig_id is its first
    // (they differ if one branching direction of the node has already been explored)
    const int node_id = stats_[nodeInfo->nodeNumber()].id;
    saveTermsOfNode(node_id, tmp_ind, parent_basis.get(), "leaf", common_var, common_bound, common_value, tmpSolverRoot.get());
  } // loop over nodes on tree

  // Pruned terms for the nodes that Cbc removed from the tree when a better integer-feasible solution was found
  // (CbcTree::cleanTree, after the solution event); they never reach the node event, so they are not in #pruned_stats_
  for (int tmp_ind = 0; !unsolvedChildLP_ && tmp_ind < (int) cleanedNodes_.size(); tmp_ind++) {
    const int node_id = stats_[cleanedNodes_[tmp_ind]].id;
    saveTermsOfNode(node_id, tmp_ind, original_basis.get(), "pruned", common_var, common_bound, common_value, tmpSolverRoot.get());
  } // loop over nodes removed from the tree

  if (unsolvedChildLP_) {
    // The terms saved so far are incomplete; event() stops the tree and PartialBBDisjunction::prepareDisjunction discards them
    return 0;
  }

#ifdef TRACE
  printf("Full tree: %d terms (%d pruned or complement, %d infeasible); expected %d leaf and %d pruned or complement terms.\n",
      this->owner->num_terms, this->owner->num_pruned_terms, this->owner->num_infeasible_terms,
      numActiveLeafTerms, numPrunedNodes_);
  for (int i = 0; i < this->owner->num_terms; i++) {
    printf("  Term %d (%s, %s): %s\n", i, this->owner->terms[i].type.c_str(),
        this->owner->terms[i].is_feasible ? "feasible" : "infeasible", this->owner->terms[i].name.c_str());
  }
  printNodeStatistics(stats_, false);
  printNodeStatistics(pruned_stats_, false);
#endif
  // The terms must be the leaves of a full binary tree; otherwise they might not cover every integer-feasible point
  std::string reason;
  if (!isFullBinaryTree(this->owner->terms, &reason)) {
    error_msg(errorstring,
        "saveInformationWithPrunes: the %d saved terms are not the leaves of a full binary tree: %s.\n",
        this->owner->num_terms, reason.c_str());
    writeErrorToLog(errorstring, owner->params.logfile);
    fail(errorstring, true);
  }
  if (numActiveLeafTerms + numPrunedNodes_ != this->owner->num_terms) {
    // The counts are kept during the tree only as a check of the saved terms
    warning_msg(warnstring,
        "saveInformationWithPrunes: expected %d terms (%d leaf and %d pruned or complement), but saved %d.\n",
        numActiveLeafTerms + numPrunedNodes_, numActiveLeafTerms, numPrunedNodes_, this->owner->num_terms);
  }
  this->owner->built_as_full_tree = true;
  // The limit on leaves (-d) counts the active leaves only; show the size of the full tree as well
  printf("Full tree saved: %d active leaf terms, %d pruned or complement terms, %d infeasible terms (of all kinds); %d terms in total (leaf limit %d).\n",
      this->owner->num_terms - this->owner->num_pruned_terms, this->owner->num_pruned_terms,
      this->owner->num_infeasible_terms, this->owner->num_terms, maxNumLeafNodes_);
  return 0;
} /* saveInformationWithPrunes */

/**
 * @details Save the term(s) for the branch(es) left at a node that was on the tree:
 * each child is a "leaf" for a node still on the tree, or "pruned" for a node that Cbc removed from it
 * (see #cleanedNodes_). The complement terms on the way from the root are created first.
 *
 * @param node_id The node's latest record in #stats_
 * @param tmp_ind Index of the node (for messages)
 * @param basis Warm start for the node's LP
 * @param common_var The bounds tightened at the root (and similarly \p common_bound, \p common_value)
 * @param tmpSolverRoot The LP relaxation of the original problem, without any of the bounds
 */
void VPCEventHandler::saveTermsOfNode(const int node_id, const int tmp_ind, const CoinWarmStartBasis* const basis,
    const std::string& term_type, const std::vector<int>& common_var, const std::vector<int>& common_bound,
    const std::vector<double>& common_value, const SolverInterface* const tmpSolverRoot) {
  verify(0 <= node_id && node_id < (int) stats_.size(), "saveTermsOfNode: node_id must be in stats_.");
  const int orig_node_id = stats_[node_id].orig_id;
  std::unique_ptr<SolverInterface> tmpSolverBase(dynamic_cast<SolverInterface*>(originalSolver_->clone()));
  setLPSolverParameters(tmpSolverBase.get(), owner->params.get(VERBOSITY), owner->params.get(TIMELIMIT));
  for (int i = 0; i < (int) common_var.size(); i++) {
    addVarBound(tmpSolverBase.get(), common_var[i], common_bound[i], common_value[i]);
  }

  // Order the decisions leading to the node, and create the complement terms on the way from the root
  sortBranchingDecisions(node_id);
  recursivelyCreateStrongBranchingTerms(node_id, common_var, common_bound,
      common_value, tmpSolverBase.get(), tmpSolverRoot);
  if (unsolvedChildLP_) {
    return;
  }

  // Apply the bounds changed between the root and this node
  const int curr_num_changed_bounds = (orig_node_id == 0) ? 0 : stats_[orig_node_id].changed_var.size();
  std::vector<int> term_var = common_var, term_bound = common_bound;
  std::vector<double> term_value = common_value;
  for (int i = 0; i < curr_num_changed_bounds; i++) {
    addVarBound(tmpSolverBase.get(), stats_[orig_node_id].changed_var[i],
        stats_[orig_node_id].changed_bound[i], stats_[orig_node_id].changed_value[i],
        term_var, term_bound, term_value);
  }

  // The node's LP (bounds on continuous variables were dropped, so its value may be below the one in the tree)
  if (!setWarmStartAndResolve(tmpSolverBase.get(), basis, tmp_ind, node_id, term_type == "leaf" ? "parent" : "pruned")) {
    return;
  }

  // Now we check the branch or branches left for this node
  const bool isLeaf = (term_type == "leaf");
  const int branching_index = stats_[node_id].branch_index;
  const int branching_variable = stats_[node_id].variable;
  int branching_way = stats_[node_id].way;
  double branching_value = (branching_way <= 0) ? stats_[node_id].ub : stats_[node_id].lb;

#ifdef TRACE
  printf("\n## Solving first child of %s node %d (term %d). ##\n",
      isLeaf ? "parent" : "pruned", tmp_ind + 1, this->owner->num_terms);
#endif
  bool hasFeasibleChild = setupDisjunctiveTerm(tmpSolverBase.get(), term_var, term_bound, term_value,
      branching_variable, branching_way == 1 ? 0 : 1, branching_value, term_type, tmpSolverRoot,
      isLeaf ? node_id : -1);
  if (unsolvedChildLP_) {
    return;
  }

  if (branching_index == 0) { // should we compute a second branch?
#ifdef TRACE
    printf("\n## Solving second child of %s node %d (term %d). ##\n",
        isLeaf ? "parent" : "pruned", tmp_ind + 1, this->owner->num_terms);
#endif
    branching_way = (stats_[node_id].way <= 0) ? 1 : 0;
    branching_value = (branching_way <= 0) ? branching_value - 1 : branching_value + 1;
    const bool childIsFeasible = setupDisjunctiveTerm(tmpSolverBase.get(), term_var, term_bound, term_value,
        branching_variable, branching_way == 1 ? 0 : 1, branching_value, term_type, tmpSolverRoot,
        isLeaf ? node_id : -1);
    hasFeasibleChild = hasFeasibleChild || childIsFeasible;
  } // end second branch computation

  if (hasFeasibleChild) {
    if (stats_[node_id].depth + 1 < owner->data.min_node_depth) {
      owner->data.min_node_depth = stats_[node_id].depth + 1;
    }
    if (stats_[node_id].depth + 1 > owner->data.max_node_depth) {
      owner->data.max_node_depth = stats_[node_id].depth + 1;
    }
  }
} /* saveTermsOfNode */

/**
 * @details With the full tree: the nodes on the tree at the last solution event (#nodesBeforeClean_) that are
 * no longer on it were removed by Cbc (CbcTree::cleanTree), because the new incumbent cuts them off.
 * Add them to #cleanedNodes_, and count each branch they had left as a pruned term (#numPrunedNodes_).
 * Called at the tree status event, which comes after the clean and before the next node is processed.
 */
void VPCEventHandler::updateCleanedNodes() {
  if (nodesBeforeClean_.empty()) {
    return;
  }
  std::set<int> onTree;
  for (int i = 0; i < model_->tree()->size(); i++) {
    const CbcNode* const node = model_->tree()->nodePointer(i);
    if (node && node->nodeInfo()) {
      onTree.insert(node->nodeInfo()->nodeNumber());
    }
  }
  for (const std::pair<int, int>& node : nodesBeforeClean_) {
    if (onTree.find(node.first) == onTree.end() && node.second > 0) {
      verify(0 <= node.first && node.first < (int) stats_.size(),
          "updateCleanedNodes: a node removed from the tree is not in the tree statistics.");
      cleanedNodes_.push_back(node.first);
      numPrunedNodes_ += node.second;
    }
  }
  nodesBeforeClean_.clear();
} /* updateCleanedNodes */

/**
 * @details Drop all tightened bounds on continuous variables: terms are defined by bounds on integer variables.
 * Dropping a bound only enlarges a term, so the terms still cover every integer-feasible point.
 * The bounds kept are stored as exact integers (#integerBoundValue).
 */
void VPCEventHandler::removeContinuousVariableTightenedBounds(std::vector<NodeStatistics>& stat_vec) {
  for (NodeStatistics& stats : stat_vec) {
    const int branch_var = stats.variable;
    verify(stats.found_integer_solution || branch_var < 0 || originalSolver_->isInteger(branch_var),
        "removeContinuousVariableTightenedBounds: branching variable " + std::to_string(branch_var) + " is not integer.");
    std::vector<int> var, bound;
    std::vector<double> value;
    for (int i = 0; i < (int) stats.changed_var.size(); i++) {
      if (originalSolver_->isInteger(stats.changed_var[i])) {
        var.push_back(stats.changed_var[i]);
        bound.push_back(stats.changed_bound[i]);
        value.push_back(integerBoundValue(stats.changed_bound[i], stats.changed_value[i]));
      }
    }
    stats.changed_var = var;
    stats.changed_bound = bound;
    stats.changed_value = value;
  }
} /* removeContinuousVariableTightenedBounds */

/**
 * @details Reorder the bound changes leading to node \p node_id as: the parent's (in order, from the root),
 * then the parent's branching decision, then the bounds tightened at this node.
 * The bounds changed at the root are not included (they are in the common vectors of #saveInformationWithPrunes).
 */
void VPCEventHandler::sortBranchingDecisions(const int node_id) {
  verify(0 <= node_id && node_id < (int) stats_.size(), "sortBranchingDecisions: node_id must be in stats_.");

  // The tightenings at this node are in its first record (orig_id).
  // Use the parent of that record: a later record of the parent may have been made after it branched again.
  const int orig_node_id = stats_[node_id].orig_id;
  const int parent_id = stats_[orig_node_id].parent_id; // to get the parent's branching decision
  const int orig_parent_id = (parent_id >= 0) ? stats_[parent_id].orig_id : -1; // to get the tightenings at the parent

  if (sorted_nodes_.find(orig_node_id) == sorted_nodes_.end()) {
    // Sort the parent first, unless it is the root
    if (orig_parent_id > 0) {
      sortBranchingDecisions(parent_id);
    }

    // Start with the parent's decisions (not the root's, which are common to all terms)
    std::vector<int> parent_var, parent_bound;
    std::vector<double> parent_value;
    if (orig_parent_id > 0) {
      parent_var = stats_[orig_parent_id].changed_var;
      parent_bound = stats_[orig_parent_id].changed_bound;
      parent_value = stats_[orig_parent_id].changed_value;
    }

    // Then the parent's branching decision
    if (orig_parent_id >= 0) {
      const int bound = (stats_[parent_id].way == 1) ? 0 : 1;
      const double val = (bound == 0) ? stats_[parent_id].lb : stats_[parent_id].ub;
      parent_var.push_back(stats_[parent_id].variable);
      parent_bound.push_back(bound);
      parent_value.push_back(val);
    }

    // End with the bounds tightened at this node
    const std::vector<int> differing_indices =
        findIndicesOfDifference(stats_[orig_node_id].changed_var, parent_var,
            stats_[orig_node_id].changed_bound, parent_bound,
            stats_[orig_node_id].changed_value, parent_value);
    const std::vector<int> node_exclusive_var = subselectVector(stats_[orig_node_id].changed_var, differing_indices);
    const std::vector<int> node_exclusive_bound = subselectVector(stats_[orig_node_id].changed_bound, differing_indices);
    const std::vector<double> node_exclusive_val = subselectVector(stats_[orig_node_id].changed_value, differing_indices);

    stats_[orig_node_id].changed_var = parent_var;
    stats_[orig_node_id].changed_bound = parent_bound;
    stats_[orig_node_id].changed_value = parent_value;
    stats_[orig_node_id].changed_var.insert(stats_[orig_node_id].changed_var.end(),
        node_exclusive_var.begin(), node_exclusive_var.end());
    stats_[orig_node_id].changed_bound.insert(stats_[orig_node_id].changed_bound.end(),
        node_exclusive_bound.begin(), node_exclusive_bound.end());
    stats_[orig_node_id].changed_value.insert(stats_[orig_node_id].changed_value.end(),
        node_exclusive_val.begin(), node_exclusive_val.end());
  }

  sorted_nodes_.insert(orig_node_id);
} /* sortBranchingDecisions */

/**
 * @details Find whether the node with id \p orig_node_id is under the down or the up branch of the root,
 * and update the bound on that side (RootTerm::boundD or RootTerm::boundU) with the objective of \p term.
 */
void VPCEventHandler::updateDualBound(const int orig_node_id, const DisjunctiveTerm& term) {
  // stats_[0].way tells us which is the first child of the root node;
  // the other node with -1 as a parent is therefore the second child
  bool is_down = false, is_up = false;
  int curr_id = orig_node_id;
  const int way = stats_[0].way;
  for (int iter = 0; !is_down && !is_up; iter++) {
    if (curr_id < 0 || curr_id >= (int) stats_.size() || iter > (int) stats_.size()) {
      return; // malformed statistics; leave the bounds as they are
    }
    if (stats_[curr_id].parent_id == -1) {
      if (curr_id == 0) { // the first child of the root
        if (way <= 0)
          is_down = true;
        else
          is_up = true;
      } else { // the second child
        if (way <= 0)
          is_up = true;
        else
          is_down = true;
      }
    } else {
      curr_id = stats_[curr_id].parent_id;
    }
  }
  double& bound = is_down ? this->owner->root.boundD : this->owner->root.boundU;
  if (lessThanVal(term.obj, bound)) {
    bound = term.obj;
  }
} /* updateDualBound */

/**
 * @details Solve the term that adds one branching decision (\p branching_variable, \p branching_bound, \p branching_value)
 * to the bounds already applied in \p tmpSolverParent (listed in \p term_var, \p term_bound, \p term_val), and save it.
 *
 * @param tmpSolverParent Solver with the term's bounds (except the last decision) applied; not changed
 * @param term_type "leaf" (a child of an active node), "pruned", or "complement"
 * @param tmpSolverRoot The LP relaxation of the original problem, without any of the bounds; used for basis_extended
 * @param orig_node_id For a leaf, the id of its parent node in #stats_; -1 otherwise
 *
 * @return Whether the term is a feasible leaf. If the term's LP stops without a proof, or the time limit is reached,
 * #unsolvedChildLP_ is set, the term is not saved, and false is returned.
 */
bool VPCEventHandler::setupDisjunctiveTerm(
    const SolverInterface* const tmpSolverParent, const std::vector<int>& term_var,
    const std::vector<int>& term_bound, const std::vector<double>& term_val,
    const int branching_variable, const int branching_bound, const double branching_value,
    const std::string& term_type, const SolverInterface* const tmpSolverRoot, const int orig_node_id) {
  if (stopOnTimeLimitWhileSaving()) {
    return false;
  }

  // tmpSolverParent has the term_ bounds applied
  checkBounds(tmpSolverParent, term_var, term_bound, term_val);
  verify(-1 <= orig_node_id && orig_node_id < static_cast<int>(stats_.size()),
      "setupDisjunctiveTerm: orig_node_id must be -1 or a node in stats_.");
  verify(term_type == "pruned" || term_type == "complement" || term_type == "leaf",
      "setupDisjunctiveTerm: term_type must be pruned, complement, or leaf.");
  verify((0 <= orig_node_id) == (term_type == "leaf"),
      "setupDisjunctiveTerm: orig_node_id must be nonnegative if and only if term_type is leaf.");
  checkColumnAndBound(tmpSolverParent, branching_variable, branching_bound);

  // Solve the term
  std::unique_ptr<SolverInterface> tmpSolverNode(dynamic_cast<SolverInterface*>(tmpSolverParent->clone()));
  addVarBound(tmpSolverNode.get(), branching_variable, branching_bound, branching_value);
  tmpSolverNode->resolve();
  const bool isOptimal = checkSolverOptimality(tmpSolverNode.get(), true);
  if (!isOptimal && stopOnUnsolvedTermLP(tmpSolverNode.get(), "a disjunctive term")) {
    return false;
  }
  if (isOptimal) {
    enableFactorization(tmpSolverNode.get(), owner->params.get(doubleParam::EPS)); // this may change the solution slightly
  }

  // Create the term
  DisjunctiveTerm term;
  term.type = term_type;
  term.is_feasible = isOptimal;
  term.obj = isOptimal ? tmpSolverNode->getObjValue() : std::numeric_limits<double>::max();
  term.basis = dynamic_cast<CoinWarmStartBasis*>(tmpSolverNode->getWarmStart());
  // Bound values of integer variables, stored as exact integers (as addVarBound sets them)
  term.changed_var = term_var;
  term.changed_bound = term_bound;
  term.changed_value.resize(term_val.size());
  for (int i = 0; i < static_cast<int>(term_val.size()); i++) {
    term.changed_value[i] = integerBoundValue(term_bound[i], term_val[i]);
  }
  term.changed_var.push_back(branching_variable);
  term.changed_bound.push_back(branching_bound);
  term.changed_value.push_back(integerBoundValue(branching_bound, branching_value));
  {
    const int num_changed = term.changed_var.size();
    std::vector<std::vector<int> > indices(num_changed);
    std::vector<std::vector<double> > coeff(num_changed);
    std::vector<double> rhs(num_changed);
    for (int i = 0; i < num_changed; i++) {
      indices[i].assign(1, term.changed_var[i]);
      coeff[i].assign(1, (term.changed_bound[i] <= 0) ? 1. : -1.);
      rhs[i] = coeff[i][0] * term.changed_value[i];
    }
    Disjunction::setCgsName(term.name, num_changed, indices, coeff, rhs, false);
    if (!this->owner->name.empty()) {
      this->owner->name += " V ";
    }
    this->owner->name += term.name;
  }
  owner->terms.push_back(term);
  owner->num_terms++;
  if (!term.is_feasible) {
    owner->num_infeasible_terms++;
  }
  if (term.type != "leaf") {
    owner->num_pruned_terms++;
  }
  const int term_ind = owner->terms.size() - 1;

  // The term's basis with its bounds added as rows to the original LP (the "extended" solver), as a warm start for reuse
  OsiSolverInterface* extSolverPtr = NULL;
  owner->getSolverForTerm(extSolverPtr, term_ind, tmpSolverRoot, false,
      owner->params.get(doubleConst::DIFFEPS), owner->params.logfile, true);
  std::unique_ptr<OsiSolverInterface> extSolver(extSolverPtr);
  bool keepExtendedBasis = (extSolver != nullptr);
  if (keepExtendedBasis && term.is_feasible) {
    bool extIsOptimal = checkSolverOptimality(extSolver.get(), true);
    if (extIsOptimal) {
      enableFactorization(extSolver.get(), owner->params.get(doubleParam::EPS));
      extIsOptimal = checkSolverOptimality(extSolver.get(), true);
    }
    if (!extIsOptimal) {
      bool onTime = false;
      if (lpStoppedOnLimit(extSolver.get(), onTime) && onTime) {
        stopOnUnsolvedTermLP(extSolver.get(), "a disjunctive term with its bounds as rows");
        return false;
      }
      warning_msg(warnstring,
          "Term %d of the full tree is optimal with its bounds changed, but not with its bounds added as rows; "
          "its basis_extended is not saved.\n", term_ind + 1);
      keepExtendedBasis = false;
    } else {
      // Both solvers have the same feasible region, so the values should match (#68: compare by ratio)
      const double diffeps = owner->params.get(doubleConst::DIFFEPS);
      if (!isVal(extSolver->getObjValue(), term.obj, diffeps)) {
        extSolver->resolve();
      }
      const double ratio = objectiveMismatchRatio(extSolver->getObjValue(), term.obj, diffeps);
      if (greaterThanVal(ratio, 1.03) || !checkSolverOptimality(extSolver.get(), true)) {
        warning_msg(warnstring,
            "Objective of term %d of the full tree with its bounds added as rows is %s, but %s with its bounds changed; "
            "its basis_extended is not saved.\n", term_ind + 1,
            stringValue(extSolver->getObjValue(), "%1.6f").c_str(), stringValue(term.obj, "%1.6f").c_str());
        keepExtendedBasis = false;
      } else if (!isVal(extSolver->getObjValue(), term.obj, diffeps) && owner->params.get(intParam::VERBOSITY) > 0) {
        warning_msg(warnstring,
            "Objective of term %d of the full tree with its bounds added as rows is %s, but %s with its bounds changed.\n",
            term_ind + 1, stringValue(extSolver->getObjValue(), "%1.6f").c_str(), stringValue(term.obj, "%1.6f").c_str());
      }
    }
  } else if (keepExtendedBasis) {
    // The term is infeasible: its extended basis is kept only if the extended LP is proven infeasible too.
    // On any other status (including a stop on the time or iteration limit), it is dropped;
    // the term itself is still valid, and the time limit is checked again before the next term.
    if (!extSolver->isProvenPrimalInfeasible()) {
      bool onTime = false;
      const bool onLimit = lpStoppedOnLimit(extSolver.get(), onTime);
      if (owner->params.get(intParam::VERBOSITY) > 0 || !onLimit) {
        warning_msg(warnstring,
            "Term %d of the full tree is infeasible with its bounds changed, but its LP with its bounds added as rows "
            "is not proven infeasible%s; its basis_extended is not saved.\n", term_ind + 1,
            onLimit ? (onTime ? " (stopped on the time limit)" : " (stopped on the iteration limit)") : "");
      }
      keepExtendedBasis = false;
    }
  }
  if (keepExtendedBasis) {
    owner->terms[term_ind].basis_extended = extSolver->getWarmStart();
  }

  if (term.type == "leaf" && term.is_feasible) {
    updateDualBound(orig_node_id, term);
    return true;
  }
  return false;
} /* setupDisjunctiveTerm (full tree) */

/**
 * @details Given the bounds tightened at a node beyond its parent's (\p child_exclusive_var etc.),
 * create a complement term for each, in order: the term with the bounds of the parent,
 * the earlier tightened bounds, and the other side of this one.
 *
 * @param tmpSolver Solver with the parent's bounds (\p parent_var etc.) applied, but not the child's; not changed
 * @param tmpSolverRoot The LP relaxation of the original problem, without any of the bounds
 */
void VPCEventHandler::createStrongBranchingTerms(
    const std::vector<int>& child_exclusive_var, const std::vector<int>& child_exclusive_bound,
    const std::vector<double>& child_exclusive_val, const SolverInterface* const tmpSolver,
    const SolverInterface* const tmpSolverRoot, const std::vector<int>& parent_var,
    const std::vector<int>& parent_bound, const std::vector<double>& parent_val) {
  if (unsolvedChildLP_) {
    return;
  }
  checkBounds(tmpSolver, parent_var, parent_bound, parent_val);
  checkBounds(tmpSolver, child_exclusive_var, child_exclusive_bound, child_exclusive_val, false);
  checkBounds(tmpSolverRoot, parent_var, parent_bound, parent_val, false);

  // Solver and bounds of the parent of each complement term
  std::unique_ptr<SolverInterface> tmpSolverParent(dynamic_cast<SolverInterface*>(tmpSolver->clone()));
  std::vector<int> term_var = parent_var, term_bound = parent_bound;
  std::vector<double> term_val = parent_val;
  for (int idx = 0; idx < (int) child_exclusive_var.size() && !unsolvedChildLP_; idx++) {
    // The other side of x >= v is x <= v - 1, and of x <= v it is x >= v + 1
    const int bound = (child_exclusive_bound[idx] == 0) ? 1 : 0;
    const double val = child_exclusive_val[idx] + ((child_exclusive_bound[idx] == 0) ? -1 : 1);
    setupDisjunctiveTerm(tmpSolverParent.get(), term_var, term_bound, term_val,
        child_exclusive_var[idx], bound, val, "complement", tmpSolverRoot);
    addVarBound(tmpSolverParent.get(), child_exclusive_var[idx], child_exclusive_bound[idx],
        child_exclusive_val[idx], term_var, term_bound, term_val);
  }
} /* createStrongBranchingTerms */

/**
 * @details Create the complement terms for the bounds tightened at node \p node_id and at each of its ancestors
 * (each node only once, tracked by #checked_nodes_).
 *
 * @param common_var The bounds tightened at the root (and similarly \p common_bound, \p common_value)
 * @param tmpSolverBase Solver with the common bounds applied; not changed
 * @param tmpSolverRoot The LP relaxation of the original problem, without any of the bounds
 */
void VPCEventHandler::recursivelyCreateStrongBranchingTerms(
    const int node_id, const std::vector<int>& common_var,
    const std::vector<int>& common_bound, const std::vector<double>& common_value,
    const SolverInterface* const tmpSolverBase, const SolverInterface* const tmpSolverRoot) {
  if (unsolvedChildLP_) {
    return;
  }
  checkBounds(tmpSolverBase, common_var, common_bound, common_value);
  checkBounds(tmpSolverRoot, common_var, common_bound, common_value, false);
  verify(0 <= node_id && node_id < (int) stats_.size(), "recursivelyCreateStrongBranchingTerms: node_id must be in stats_.");

  // Use the first record of the node (orig_id) and the parent of that record, as in #sortBranchingDecisions
  const int orig_node_id = stats_[node_id].orig_id;
  const int parent_id = stats_[orig_node_id].parent_id;
  if (parent_id < 0 || checked_nodes_.find(orig_node_id) != checked_nodes_.end()) {
    return; // the root (its tightened bounds are handled by the caller), or already done
  }
  const int orig_parent_id = stats_[parent_id].orig_id;

  // The ancestors first
  recursivelyCreateStrongBranchingTerms(parent_id, common_var, common_bound,
      common_value, tmpSolverBase, tmpSolverRoot);
  if (unsolvedChildLP_) {
    return;
  }

  // Are more bounds tightened at the node than its parent's and the parent's branching decision?
  // (For a child of the root, the root's own tightened bounds are in the common vectors, not in the root's record.)
  if ((stats_[orig_node_id].changed_var.size() > 1 && orig_parent_id == 0) ||
      (stats_[orig_node_id].changed_var.size() > stats_[orig_parent_id].changed_var.size() + 1)) {
    std::unique_ptr<SolverInterface> tmpSolver(dynamic_cast<SolverInterface*>(tmpSolverBase->clone()));
    std::vector<int> term_var = common_var, term_bound = common_bound;
    std::vector<double> term_value = common_value;

    // The parent's bounds (not for a child of the root)
    if (orig_parent_id > 0) {
      for (int idx = 0; idx < (int) stats_[orig_parent_id].changed_var.size(); idx++) {
        addVarBound(tmpSolver.get(), stats_[orig_parent_id].changed_var[idx],
            stats_[orig_parent_id].changed_bound[idx], stats_[orig_parent_id].changed_value[idx],
            term_var, term_bound, term_value);
      }
    }

    // The parent's branching decision
    addVarBound(tmpSolver.get(), stats_[parent_id].variable, stats_[parent_id].way <= 0 ? 1 : 0,
        stats_[parent_id].way <= 0 ? stats_[parent_id].ub : stats_[parent_id].lb,
        term_var, term_bound, term_value);

    // The bounds tightened at the node
    const std::vector<int> differing_indices =
        findIndicesOfDifference(stats_[orig_node_id].changed_var, term_var,
            stats_[orig_node_id].changed_bound, term_bound,
            stats_[orig_node_id].changed_value, term_value);
    const std::vector<int> child_exclusive_var = subselectVector(stats_[orig_node_id].changed_var, differing_indices);
    const std::vector<int> child_exclusive_bound = subselectVector(stats_[orig_node_id].changed_bound, differing_indices);
    const std::vector<double> child_exclusive_val = subselectVector(stats_[orig_node_id].changed_value, differing_indices);

    createStrongBranchingTerms(child_exclusive_var, child_exclusive_bound,
        child_exclusive_val, tmpSolver.get(), tmpSolverRoot, term_var, term_bound, term_value);
  }

  checked_nodes_.insert(orig_node_id);
} /* recursivelyCreateStrongBranchingTerms */

/**
 * @details As in #saveInformation (#81 / PR #100), an LP that stops on a time or iteration limit
 * ends the saving (#unsolvedChildLP_ is set and false is returned); any other status that is not optimal is an error.
 * No objective is compared: bounds on continuous variables were dropped, so the value may differ from the one in the tree.
 *
 * @param tmp_ind Index of the node among the nodes on the tree (-1 for the root LP)
 * @param what "root" or "parent", for messages
 */
bool VPCEventHandler::setWarmStartAndResolve(SolverInterface* const solver, const CoinWarmStartBasis* const basis,
    const int tmp_ind, const int node_id, const char* const what) {
  if (basis && !(solver->setWarmStart(basis))) {
    error_msg(errorstring, "Warm start information not accepted for %s node %d/%d (node id %d) while saving the full tree.\n",
        what, tmp_ind + 1, numNodesOnTree_, node_id);
    writeErrorToLog(errorstring, owner->params.logfile);
    fail(errorstring, true);
  }
  solver->resolve();
  if (checkSolverOptimality(solver, false)) {
    return true;
  }
  bool onTime = false;
  if (lpStoppedOnLimit(solver, onTime)) {
    warning_msg(warnstring,
        "LP of %s node %d/%d (node id %d) stopped on %s limit while saving the full tree. "
        "No cuts will be generated from this partial branch-and-bound tree.\n",
        what, tmp_ind + 1, numNodesOnTree_, node_id, onTime ? "the time" : "an iteration");
    this->unsolvedChildLP_ = true;
    return false;
  }
  error_msg(errorstring, "LP of %s node %d/%d (node id %d) not proven optimal while saving the full tree.\n",
      what, tmp_ind + 1, numNodesOnTree_, node_id);
  writeErrorToLog(errorstring, owner->params.logfile);
  fail(errorstring, true);
} /* setWarmStartAndResolve */

/**
 * @details Called for an LP of the full tree that is not proven optimal.
 * A proven infeasible LP is a valid (infeasible) term: return false.
 * Anything else (time or iteration limit, numerical trouble) is not treated as infeasible (#72),
 * and does not stop the run (#80): warn, set #unsolvedChildLP_ (so the disjunction is discarded), and return true.
 */
bool VPCEventHandler::stopOnUnsolvedTermLP(const OsiSolverInterface* const solver, const char* const what) {
  if (solver->isProvenPrimalInfeasible()) {
    return false;
  }
  bool onTime = false;
  const bool onLimit = lpStoppedOnLimit(solver, onTime);
  warning_msg(warnstring,
      "LP of %s of the full tree (term %d) %s. No cuts will be generated from this partial branch-and-bound tree.\n",
      what, this->owner->num_terms + 1,
      onLimit ? (onTime ? "stopped on the time limit" : "stopped on an iteration limit")
              : "ended neither optimal nor proven infeasible");
  this->unsolvedChildLP_ = true;
  return true;
} /* stopOnUnsolvedTermLP */

/**
 * @details Saving the full tree solves two LPs per term, and the tree can have many more terms than active leaves,
 * so check the cut-generation time limit (TIMELIMIT, on the timer shared with CglVPC) before each term.
 * Without a timer (e.g., a PartialBBDisjunction used on its own), nothing is checked.
 */
bool VPCEventHandler::stopOnTimeLimitWhileSaving() {
  if (unsolvedChildLP_) {
    return true;
  }
  if (!owner || !owner->timer) {
    return false;
  }
  // As CglVPC::reachedTimeLimit does
  if (!owner->timer->reachedTimeLimit(CglVPC::VPCTimeStatsName[static_cast<int>(CglVPC::VPCTimeStats::TOTAL_TIME)],
        owner->params.get(doubleParam::TIMELIMIT))) {
    return false;
  }
  warning_msg(warnstring,
      "Time limit reached while saving the full tree (after %d terms). No cuts will be generated from this partial branch-and-bound tree.\n",
      this->owner->num_terms);
  this->unsolvedChildLP_ = true;
  return true;
} /* stopOnTimeLimitWhileSaving */
