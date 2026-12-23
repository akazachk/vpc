/**
 * @file GomoryBBDisjunction.hpp
 * @author A. M. Kazachkov
 * @date 2026-12-22
 */
#pragma once

#include "PartialBBDisjunction.hpp"

/**
 * @brief Disjunction from a partial branch-and-bound tree that may branch on general splits
 *
 * @details The tree is built by this class directly (it does not use Cbc).
 * The node with the smallest objective value is expanded first.
 * At a node, the candidates are taken from the most fractional integer variables x_j:
 * the variable split (x_j <= floor) v (x_j >= floor + 1) and/or
 * the "Gomory split" (pi x <= pi_0) v (pi x >= pi_0 + 1), in which pi is the integer vector
 * behind the Gomory mixed-integer cut of the row of the simplex tableau of the node in which x_j is basic.
 * All candidates are evaluated by solving both child relaxations, and the one with the best product score is taken.
 * Which candidates are allowed is set by intParam::PARTIAL_BB_GOMORY_SPLITS.
 *
 * A leaf is stored as a DisjunctiveTerm with the changed variable bounds in DisjunctiveTerm::changed_var
 * and the general split inequalities, in >= form, in DisjunctiveTerm::ineqs.
 * For each such inequality, DisjunctiveTerm::ineqs_lb has a lower bound on its activity that is valid
 * for every feasible solution of the original problem, as needed for monoidal strengthening.
 *
 * Every split is valid for all integer-feasible points and only infeasible children are discarded,
 * so the leaves form a valid disjunction (no node is pruned by bound).
 */
class GomoryBBDisjunction : public PartialBBDisjunction {
public:
  /// Statistics about the general splits used in the tree
  struct GomoryBBData {
    int num_branchings = 0; ///< number of nodes that were branched on
    int num_gomory_branchings = 0; ///< number of these in which a Gomory split was chosen
    int num_infeasible_children = 0; ///< number of children that were LP-infeasible
    int num_directions = 0; ///< number of distinct vectors pi used
    int num_lps = 0; ///< number of LPs solved (including strong branching)
    int total_split_support = 0; ///< sum over the Gomory splits chosen of the number of nonzeros of pi
    int max_split_coeff = 0; ///< largest absolute value of a coefficient of a chosen pi
    /// @brief Reset all values
    void initialize() {
      num_branchings = 0;
      num_gomory_branchings = 0;
      num_infeasible_children = 0;
      num_directions = 0;
      num_lps = 0;
      total_split_support = 0;
      max_split_coeff = 0;
    }
  } gomory_data; ///< Statistics about the general splits used in the tree

  /// @brief Param constructor
  GomoryBBDisjunction(const VPCParametersNamespace::VPCParameters& params);

  /// @brief Copy and param constructor
  GomoryBBDisjunction(const GomoryBBDisjunction& source, const VPCParametersNamespace::VPCParameters& params);

  /// @brief Default constructor
  GomoryBBDisjunction();

  /// @brief Copy constructor
  GomoryBBDisjunction(const GomoryBBDisjunction& source);

  /// @brief Destructor
  ~GomoryBBDisjunction();

  /// @brief Assignment operator
  GomoryBBDisjunction& operator=(const GomoryBBDisjunction& source);

  /// @brief Clone
  virtual GomoryBBDisjunction* clone() const;

  /// @brief For clearing things and setting up the disjunction as new
  virtual void setupAsNew();

  /// @brief Prepare a new disjunction
  virtual DisjExitReason prepareDisjunction(const OsiSolverInterface* const si);

protected:
  /// @brief Initialize values of class members
  void initialize(
      const GomoryBBDisjunction* const source = NULL,
      const VPCParametersNamespace::VPCParameters* const params = NULL);
}; /* GomoryBBDisjunction */

/// @brief Create the partial branch-and-bound disjunction selected by intParam::PARTIAL_BB_GOMORY_SPLITS
/// (#PartialBBDisjunction if 0, #GomoryBBDisjunction otherwise)
PartialBBDisjunction* newPartialBBDisjunction(const VPCParametersNamespace::VPCParameters& params);
