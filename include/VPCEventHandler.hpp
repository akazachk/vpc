/**
 * @file VPCEventHandler.hpp
 * @brief Custom event handler for Cbc for partial b&b tree generation (requires use of USE_CBC)
 *
 * @author A. M. Kazachkov
 * @date 2018-12-25
 */
#pragma once

#include <set>
#include <utility> // pair
#include <string>
#include <vector>
#include <memory> // unique_ptr

class PartialBBDisjunction;
class OsiCuts;
class DisjunctiveTerm;
class CoinWarmStartBasis;
#include "SolverInterface.hpp"

#ifdef USE_CBC
#include <CbcEventHandler.hpp>
#include <CbcNode.hpp>

class VPCEventHandler;
enum class PruneNodeOption;

/// @brief Useful data structure for COIN-OR tracking
struct NodeStatistics {
  int id = -1; ///< in stats vector
  int parent_id = -1; ///< in stats vector
  int variable = -1; ///< variable we will branch on if this node is popped
  int branch_index = -1; ///< how many times we have branched from this node
  int way = -2; ///< which way we will branch if this node is popped (+1 = up, -1 = down)
  double obj = std::numeric_limits<double>::max(); ///< objective at this node
  double value = -1; ///< value of the variable at the solution of the parent, I believe
  double lb = -1; ///< new lb
  double ub = -1; ///< new ub
  int orig_id = -1; ///< first time this node appeared in stats
  int number = -1; ///< this is the number in the tree, not stats vector (differs from Cbc count)
  int depth = -1; ///< depth of the node in the tree
  bool found_integer_solution = false; ///< was an integer-feasible solution found during this node exploration? (may have been during strong branching)
  double integer_obj = std::numeric_limits<double>::max(); ///< integer objective at this node
  std::string changed_bounds; ///< string concatenating bounds changed at this node
  std::vector<int> changed_var; ///< vector of variable indices changed to get to this node
  std::vector<int> changed_bound; ///< vector with which bound (0: lower, 1: upper) changed for the changed variables
  std::vector<double> changed_value; ///< vector of new lower/upper bound for each variable that has been changed
  std::string status; ///< status of the node (normal or pruned by integrality / bound / infeasibility)
}; /* Node Statistics */

/// @brief Define the statistics for a particular node
void setNodeStatistics(NodeStatistics& stats, const CbcNode* const node,
    const CbcModel* const model, const std::vector<NodeStatistics>& stats_vec,
    const std::vector<double>& originalLB,
    const std::vector<double>& originalUB, const bool will_create_child,
    const bool solution_is_found = false);
/// @brief Define the statistics to be saved for a pruned node
void setPrunedNodeStatistics(NodeStatistics& stats,
    const CbcNode* const parent_node, const CbcModel* const model,
    /*const std::vector<NodeStatistics>& stats_vec,*/const bool prune_by_integrality,
    const std::vector<double>& originalLB,
    const std::vector<double>& originalUB, const double obj,
    const bool solution_is_found,
    const PruneNodeOption& pruneReason);

/// @brief Call printNodeStatistics(const std::vector<NodeStatistics>&, const bool, FILE*)
void printNodeStatistics(const std::vector<NodeStatistics>& stats);
/// @brief Print node statistics for a vector of NodeStatistics
void printNodeStatistics(const std::vector<NodeStatistics>& stats,
    const bool print_bounds, FILE* myfile = stdout);
/// @brief Print a given node's statistics
void printNodeStatistics(const NodeStatistics& stats, const bool print_bounds,
    FILE* myfile = stdout);

/// @brief Save which bounds have been changed with respect to the original solver
void changedBounds(NodeStatistics& stats,
    const OsiSolverInterface* const solver,
    const std::vector<double>& originalLB,
    const std::vector<double>& originalUB);

/// @brief This is so user can trap events and do useful stuff.
/// CbcModel model_ is available as well as anything else you care to pass in.
class VPCEventHandler: public CbcEventHandler {
public:
  PartialBBDisjunction* owner;
  /// @brief Reason a node is pruned
  enum class PruneNodeOption {
    NO = 0, PRUNE_BY_INFEASIBILITY, PRUNE_BY_BOUND, PRUNE_BY_INTEGRALITY
  }; /* PruneNodeOption */

  /**@name Overrides */
  //@{
  /// @brief Custom event handler that keeps history of the tree
  virtual CbcAction event(CbcEvent whichEvent);
  //@}

  /**@name Constructors, destructor, etc. */
  //@{
  /** @brief Default constructor */
  VPCEventHandler();
  /** @brief VPC special constructors */
  /// @param saveFullTree Save every leaf of the tree, including pruned nodes and the other sides of bounds tightened
  ///   during the tree, as disjunctive terms (--save_full_tree; see #saveInformationWithPrunes)
  VPCEventHandler(PartialBBDisjunction* const disj, const int maxNumLeafNodes,
      const double maxTime, const bool saveFullTree = false);
  /// @brief Constructor with pointer to model (redundant as setEventHandler does)
  VPCEventHandler(CbcModel* model);
  /** Destructor */
  virtual ~VPCEventHandler();
  /** @brief The copy constructor. */
  VPCEventHandler(const VPCEventHandler& rhs);
  /// @brief Assignment
  VPCEventHandler& operator=(const VPCEventHandler& rhs);
  /// @brief Clone
  virtual CbcEventHandler* clone() const;
  //@}

  /**@name Access methods */
  //@{
  // @brief Number of nodes on the tree at the end
  inline int getNumNodesOnTree() const {
    return numNodesOnTree_;
  }
  inline int getNumNodes() const {
    return numNodes_;
  }
  /// @brief For the nodes on the tree at the end, where do we find the information in #stats_
  inline int getNodeIndex(const int i) const {
    return finalNodeIndices_[i];
  }
  inline int getNumLeafNodes() const {
    return numLeafNodes_;
  }
  inline int getMaxNumLeafNodes() const {
    return maxNumLeafNodes_;
  }
  inline int getMaxTime() const {
    return maxTime_;
  }
  inline SolverInterface* getOriginalSolver() const {
    return originalSolver_;
  }
  /// @brief set #originalSolver_ to a clone of copySolver, and call #setOriginalLB and #setOriginalUB
  SolverInterface* setOriginalSolver(const OsiSolverInterface* const copySolver,
      const bool return_old = false);
  inline int getOriginalLB(const int col) const {
    return originalLB_[col];
  }
  inline int getOriginalUB(const int col) const {
    return originalUB_[col];
  }
  void setOriginalLB(const int num_cols, const double* const vec);
  void setOriginalUB(const int num_cols, const double* const vec);
//  inline const CoinWarmStartBasis* getBasisForNode(const int node_ind) const {
//    return bases_[node_ind];
//  }
  inline std::vector<NodeStatistics> getStatsVector() const {
    return stats_;
  }
  inline std::vector<NodeStatistics> getPrunedStatsVector() const {
    return pruned_stats_;
  }
  inline const double* getIntegerFeasibleSolution() const {
    return savedSolution_.data();
  }
  inline int getNumStats() const {
    return stats_.size();
  }
  inline int getNumPrunedStats() const {
    return pruned_stats_.size();
  }
  inline bool isIntegerSolutionFound() const {
    return !savedSolution_.empty();
  }
  /// @brief Whether the LP of a child node ended neither optimal nor proven infeasible while saving the terms
  /// (or the re-solve of a parent node's LP stopped on a time or iteration limit)
  inline bool hasUnsolvedChildLP() const {
    return unsolvedChildLP_;
  }
  /// @brief Whether the full tree is saved (#saveInformationWithPrunes) rather than only the active leaves (#saveInformation)
  inline bool savesFullTree() const {
    return saveFullTree_;
  }
  /// @brief With #savesFullTree: number of leaves of the full tree that are not children of an active node,
  /// i.e., pruned nodes and the other sides of bounds tightened at a node (e.g., by strong branching)
  inline int getNumPrunedNodes() const {
    return numPrunedNodes_;
  }
  //@}

protected:
  int maxNumLeafNodes_; ///< stop when we reach this many leaf nodes (active leaves, see #numLeafNodes_; also with #saveFullTree_)
  int numCuts_; ///< number of cuts generated
  double maxTime_; ///< maximum allowable time
  bool saveFullTree_; ///< save all leaves of the full tree (pruned and complement terms too)? See #saveInformationWithPrunes

  ///@{
  /// @name Things that will be saved at the end
  int numNodesOnTree_; ///< number of active nodes on the tree
  int numLeafNodes_; ///< number of leaf nodes: branches left at the active nodes, plus one if an integer-feasible solution was found (the same with #saveFullTree_, where the pruned and complement leaves are not counted and the solution is not a term of its own)
  int numNodes_; ///< total number of nodes explored
  double obj_; ///< integer-feasible solution value
  SolverInterface* originalSolver_; ///< pointer to original solver to compare bounds
  std::vector<double> originalLB_; ///< vector of original lower bounds at the *end* of the root node processing
  std::vector<double> originalUB_; ///< vector of original upper bounds at the *end* of the root node processing
//    std::vector<CoinWarmStartBasis*> bases_; ///< bases of nodes
  std::vector<NodeStatistics> stats_; ///< all stats that we need to recreate tree
  std::vector<NodeStatistics> pruned_stats_; ///< info for all children that were pruned
  std::vector<int> finalNodeIndices_; ///< node numbers for the nodes on the final tree
  std::vector<double> savedSolution_; ///< when pruneNode_ = 3, the saved solution might have been deleted somehow
  std::unique_ptr<OsiCuts> cuts_; ///< cuts we generate
  ///@}

  ///@{
  /// @name Temporary information we want to keep during the B&B process
  std::vector<CbcNode*> currentNodes_; ///< current set of nodes on the tree
  CbcNode* parent_; ///< pointer to parent of current node being explored
  CbcNodeInfo* parentInfo_; ///< full node info for parent
  CbcNode* child_; ///< current child being explored
  PruneNodeOption pruneNode_ = PruneNodeOption::NO; ///< reason a node is pruned
  bool reachedEnd_ = false; ///< are we done?
  bool foundSolution_ = false; ///< was an integer-feasible solution found?
  bool unsolvedChildLP_ = false; ///< did the LP of a child end neither optimal nor proven infeasible, or a parent LP re-solve stop on a limit? (then the saved terms must not be used)
  int numPrunedNodes_ = 0; ///< with #saveFullTree_: number of leaves that will be pruned or complement terms (see #getNumPrunedNodes); not counted toward the leaf limit, only a check of the saved terms
  std::set<int> checked_nodes_; ///< with #saveFullTree_: nodes whose complement terms were already created
  std::set<int> sorted_nodes_; ///< with #saveFullTree_: nodes whose bound changes were already put in the order they were made
  std::vector<std::pair<int, int> > nodesBeforeClean_; ///< with #saveFullTree_: (node number, branches left) of the nodes on the tree at the last solution event
  std::vector<int> cleanedNodes_; ///< with #saveFullTree_: node numbers of the nodes Cbc removed from the tree after a better solution was found (CbcTree::cleanTree); their children are pruned terms
  ///@}

  ///@{
  /// @name Helper methods

  /// @brief Copy our stuff
  void initialize(const VPCEventHandler* const rhs);

  /// @brief Save disjunctive term using only stats vector, without solving for it
  int setupDisjunctiveTermFromStats(const int orig_node_id,
      const int branching_variable, const int branching_way,
      const double branching_value, const int parent_num_changed_bounds,
      const std::vector<std::vector<int> >& parentTermIndices,
      const std::vector<std::vector<double> >& parentTermCoeff,
      const std::vector<double>& parentTermRHS,
      SolverInterface* const tmpSolver);

  /// @brief Solve for a disjunctive term
  bool setupDisjunctiveTerm(const int orig_node_id,
      const int branching_variable, const int branching_way,
      const double branching_value, const int parent_num_changed_bounds,
      const std::vector<std::vector<int> >& parentTermIndices,
      const std::vector<std::vector<double> >& parentTermCoeff,
      const std::vector<double>& parentTermRHS,
      const SolverInterface* const tmpSolverBase);

  /// @brief Clear saved information and free memory
  /// @brief Replace #savedSolution_ by Cbc's incumbent if the incumbent is better or no solution was saved
  void updateIncumbent();
  void clearInformation();

  /// @brief Save node information before we reach endSearch_
  int saveInformation();

  /// @brief If the re-solve of a parent node's LP in #saveInformation stopped on a time or iteration limit, set #unsolvedChildLP_ and return true
  bool stopOnParentLPLimit(const SolverInterface* const solver, const int tmp_ind, const int node_id);

  ///@}

  ///@{
  /// @name Saving the full tree (--save_full_tree), ported from spkelle2/vpc

  /// @brief Save every leaf of the tree as a disjunctive term: the children of the active nodes ("leaf"),
  /// the pruned nodes ("pruned"), and the other side of each bound tightened at a node ("complement");
  /// \p numActiveLeafTerms is the number of "leaf" terms expected
  int saveInformationWithPrunes(const int numActiveLeafTerms);

  /// @brief Drop the bound changes on continuous variables from each node of \p stat_vec (terms only change integer bounds)
  void removeContinuousVariableTightenedBounds(std::vector<NodeStatistics>& stat_vec);

  /// @brief Put the bound changes leading to node \p node_id in the order they were made (ancestors first)
  void sortBranchingDecisions(const int node_id);

  /// @brief Update the bound on the down or up side of the root split with the objective of \p term
  void updateDualBound(const int orig_node_id, const DisjunctiveTerm& term);

  /// @brief Solve and save one term of the full tree
  /// @return Whether the term is a feasible "leaf" term; check #unsolvedChildLP_ after the call
  bool setupDisjunctiveTerm(
      const SolverInterface* const tmpSolverParent, const std::vector<int>& term_var,
      const std::vector<int>& term_bound, const std::vector<double>& term_val,
      const int branching_variable, const int branching_bound, const double branching_value,
      const std::string& term_type, const SolverInterface* const tmpSolverRoot,
      const int orig_node_id = -1);

  /// @brief Create the complement terms for the bounds tightened at a node (in addition to its parent's)
  void createStrongBranchingTerms(
      const std::vector<int>& child_exclusive_var, const std::vector<int>& child_exclusive_bound,
      const std::vector<double>& child_exclusive_val, const SolverInterface* const tmpSolver,
      const SolverInterface* const tmpSolverRoot,
      const std::vector<int>& parent_var = std::vector<int>(),
      const std::vector<int>& parent_bound = std::vector<int>(),
      const std::vector<double>& parent_val = std::vector<double>());

  /// @brief Create the complement terms for the bounds tightened at node \p node_id and its ancestors
  void recursivelyCreateStrongBranchingTerms(
      const int node_id, const std::vector<int>& common_var,
      const std::vector<int>& common_bound, const std::vector<double>& common_value,
      const SolverInterface* const tmpSolverBase, const SolverInterface* const tmpSolverRoot);

  /// @brief Set warm start \p basis in \p solver and re-solve; returns false (and sets #unsolvedChildLP_) if the LP stopped on a limit
  bool setWarmStartAndResolve(SolverInterface* const solver, const CoinWarmStartBasis* const basis,
      const int tmp_ind, const int node_id, const char* const what);

  /// @brief If an LP solved while saving the full tree is neither optimal nor proven infeasible, warn, set #unsolvedChildLP_, and return true
  bool stopOnUnsolvedTermLP(const OsiSolverInterface* const solver, const char* const what);

  /// @brief Whether the cut-generation time limit (TIMELIMIT, on the owner's timer) is reached while saving the full tree;
  /// if so, warn (once) and set #unsolvedChildLP_
  bool stopOnTimeLimitWhileSaving();
  void saveTermsOfNode(const int node_id, const int tmp_ind, const CoinWarmStartBasis* const basis,
      const std::string& term_type, const std::vector<int>& common_var, const std::vector<int>& common_bound,
      const std::vector<double>& common_value, const SolverInterface* const tmpSolverRoot);
  void updateCleanedNodes();
  ///@}
};
/* VPCEventHandler definition */
#endif // USE_CBC
