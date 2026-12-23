/**
 * @file GomoryBBDisjunction.cpp
 * @author A. M. Kazachkov
 * @date 2026-12-22
 */
#include "GomoryBBDisjunction.hpp"

#include <algorithm> // sort, min, max
#include <chrono>
#include <cmath> // floor, abs
#include <map>
#include <string>
#include <vector>

// COIN-OR
#include <CoinPackedMatrix.hpp>
#include <CoinPackedVector.hpp>
#include <CoinWarmStartBasis.hpp>
#include <OsiRowCut.hpp>

// Project files
#include "CglVPC.hpp" // get timer information too
#include "SolverHelper.hpp"
#include "SolverInterface.hpp"
#include "utility.hpp"

using namespace VPCParametersNamespace;

namespace {
/// Largest absolute value of a coefficient of a Gomory split that we accept
const int MAX_SPLIT_COEFF = 100;
/// Tolerance for a tableau coefficient to be treated as zero or integer
const double SPLIT_EPS = 1e-9;
/// Tolerance for the checks on a Gomory split
const double SPLIT_CHECK_EPS = 1e-6;
/// The search stops after this many node expansions per requested leaf
const int MAX_EXPANSIONS_PER_LEAF = 6;

/// A branching candidate: (x_var <= floor) v (x_var >= floor + 1) or (pi x <= floor) v (pi x >= floor + 1)
struct SplitCandidate {
  int var = -1; ///< variable whose tableau row the candidate comes from
  bool is_general = false; ///< false: variable split, true: general split with direction #pi
  std::vector<int> ind; ///< indices of the nonzeros of pi
  std::vector<double> coeff; ///< nonzeros of pi (integers)
  double floor_val = 0.; ///< floor of the value of the branched quantity at the node
};

/// A node of the tree, given by the changes with respect to the original relaxation
struct TreeNode {
  std::vector<int> var; ///< variables with changed bounds
  std::vector<int> bound; ///< for each var, which bound was changed: 0: lower bound, 1: upper bound
  std::vector<double> value; ///< new value of the bound
  std::vector<int> dir; ///< index of the direction pi of each general split inequality of the node
  std::vector<int> side; ///< for each of these, 0: pi x <= rhs, 1: pi x >= rhs
  std::vector<double> rhs; ///< right-hand side of each of these
  double obj = 0.; ///< objective value of the relaxation
  CoinWarmStart* basis = NULL; ///< optimal basis of the relaxation
  int depth = 0; ///< number of branchings on the path from the root
  bool is_integral = false; ///< relaxation solution satisfies integrality
  bool can_branch = true; ///< false if no candidate could be evaluated at the node
};

/// Row of a general split inequality in >= form: pi x >= rhs (side 1) or -pi x >= -rhs (side 0)
OsiRowCut makeSplitRow(const std::vector<int>& ind, const std::vector<double>& coeff,
    const int side, const double rhs, const double infinity) {
  OsiRowCut row;
  if (side == 1) {
    row.setRow(ind.size(), ind.data(), coeff.data(), false);
    row.setLb(rhs);
  } else {
    std::vector<double> neg(coeff.size());
    for (int i = 0; i < (int) coeff.size(); i++) { neg[i] = -1. * coeff[i]; }
    row.setRow(ind.size(), ind.data(), neg.data(), false);
    row.setLb(-1. * rhs);
  }
  row.setUb(infinity);
  return row;
} /* makeSplitRow */

/// Change the solver (a copy of the original relaxation) to the relaxation of a node; bounds first, then rows
void applyNode(OsiSolverInterface* const solver, const TreeNode& node,
    const std::vector<SplitCandidate>& directions) {
  for (int i = 0; i < (int) node.var.size(); i++) {
    if (node.bound[i] <= 0) {
      solver->setColLower(node.var[i], node.value[i]);
    } else {
      solver->setColUpper(node.var[i], node.value[i]);
    }
  }
  for (int i = 0; i < (int) node.dir.size(); i++) {
    const SplitCandidate& d = directions[node.dir[i]];
    const OsiRowCut row = makeSplitRow(d.ind, d.coeff, node.side[i], node.rhs[i], solver->getInfinity());
    solver->applyRowCuts(1, &row);
  }
} /* applyNode */

/// Coefficient of the split for a nonnegative integer nonbasic variable with tableau coefficient \p a,
/// when the basic variable has fractional part \p f0 (the rounding used by the Gomory mixed-integer cut)
bool roundForSplit(int& m, const double a, const double f0) {
  if (std::abs(a) > 1e6) { return false; }
  const double fl = std::floor(a + SPLIT_EPS);
  const double frac = a - fl;
  if (frac < SPLIT_EPS || frac <= f0) {
    m = static_cast<int>(fl);
  } else {
    m = static_cast<int>(fl) + 1;
  }
  return true;
} /* roundForSplit */

/**
 * @brief Compute the Gomory split of the tableau row in which integer variable \p var is basic
 *
 * @details With u the corresponding row of the basis inverse, we have u A x = u r, where r = A x are the row activities,
 * i.e., x_var + sum_k abar_k x_k - sum_i u_i r_i = 0 over the nonbasic columns k and nonbasic rows i.
 * The nonbasic integer columns, and the rows of the earlier general splits (whose activity is integer in every
 * integer-feasible point), get a rounded coefficient; all other nonbasic columns and rows get zero.
 * The solver needs to have its factorization enabled.
 *
 * @return whether a split different from the variable split was found
 */
bool computeGomorySplit(SplitCandidate& cand, const OsiSolverInterface* const solver,
    const OsiSolverInterface* const origSolver, const int var, const int basic_row,
    const std::vector<double>& x) {
  const int num_cols = solver->getNumCols();
  const int num_rows = solver->getNumRows();
  const int num_orig_rows = origSolver->getNumRows();
  const CoinPackedMatrix* const mat = solver->getMatrixByRow();
  const double f0 = x[var] - std::floor(x[var]);

  std::vector<double> u(num_rows, 0.);
  solver->getBInvRow(basic_row, u.data());

  // abar = u A
  std::vector<double> abar(num_cols, 0.);
  for (int row = 0; row < num_rows; row++) {
    if (u[row] == 0.) { continue; }
    const CoinShallowPackedVector vec = mat->getVector(row);
    const int* ind = vec.getIndices();
    const double* el = vec.getElements();
    for (int i = 0; i < vec.getNumElements(); i++) {
      abar[ind[i]] += u[row] * el[i];
    }
  }
  if (std::abs(abar[var] - 1.) > SPLIT_CHECK_EPS) {
    return false; // not the row we expect
  }

  std::vector<double> pi(num_cols, 0.);
  pi[var] = 1.;
  const double* const lb = solver->getColLower();
  const double* const ub = solver->getColUpper();
  for (int col = 0; col < num_cols; col++) {
    if (col == var || !origSolver->isInteger(col) || std::abs(abar[col]) < SPLIT_EPS) { continue; }
    if (isBasicCol(solver, col)) { continue; }
    if (ub[col] - lb[col] < SPLIT_EPS) { continue; } // fixed at this node
    bool at_lb;
    if (isNonBasicUBCol(solver, col)) {
      at_lb = false;
    } else if (isNonBasicLBCol(solver, col) || std::abs(x[col] - lb[col]) < SPLIT_EPS) {
      at_lb = true;
    } else if (std::abs(x[col] - ub[col]) < SPLIT_EPS) {
      at_lb = false;
    } else {
      return false; // nonbasic variable not at a bound
    }
    int m = 0;
    if (!roundForSplit(m, at_lb ? abar[col] : -1. * abar[col], f0)) { return false; }
    pi[col] += at_lb ? m : -1 * m;
  }

  // Rows of earlier general splits: r_i = (row i) x >= rhs_i, nonbasic at the lower bound when u_i is nonzero
  for (int row = num_orig_rows; row < num_rows; row++) {
    if (std::abs(u[row]) < SPLIT_EPS) { continue; }
    int m = 0;
    if (!roundForSplit(m, -1. * u[row], f0)) { return false; }
    if (m == 0) { continue; }
    const CoinShallowPackedVector vec = mat->getVector(row);
    const int* ind = vec.getIndices();
    const double* el = vec.getElements();
    for (int i = 0; i < vec.getNumElements(); i++) {
      pi[ind[i]] += m * el[i];
    }
  }

  cand.var = var;
  cand.is_general = true;
  cand.ind.clear();
  cand.coeff.clear();
  double val = 0.;
  for (int col = 0; col < num_cols; col++) {
    const double coeff = std::floor(pi[col] + 0.5);
    if (coeff == 0.) { continue; }
    if (std::abs(coeff) > MAX_SPLIT_COEFF) { return false; }
    cand.ind.push_back(col);
    cand.coeff.push_back(coeff);
    val += coeff * x[col];
  }
  if (cand.ind.size() <= 1) {
    return false; // variable split (or nothing)
  }
  // The fractional part of pi x at the node solution has to be that of x_var
  cand.floor_val = std::floor(val);
  const double frac = val - cand.floor_val;
  if (std::abs(frac - f0) > SPLIT_CHECK_EPS) {
    return false;
  }
  return true;
} /* computeGomorySplit */

/// Status of an LP: 0: optimal, 1: infeasible, 2: other
int lpStatus(const OsiSolverInterface* const solver) {
  if (solver->isProvenOptimal()) { return 0; }
  if (solver->isProvenPrimalInfeasible()) { return 1; }
  return 2;
} /* lpStatus */

/// Solve one child of a candidate on the node solver, then return the solver to the node relaxation
int evaluateChild(double& obj, OsiSolverInterface* const solver, const SplitCandidate& cand,
    const int side, const CoinWarmStart* const node_basis) {
  int status = 2;
  if (!cand.is_general) {
    const double old_lb = solver->getColLower()[cand.var];
    const double old_ub = solver->getColUpper()[cand.var];
    if (side == 0) {
      solver->setColUpper(cand.var, cand.floor_val);
    } else {
      solver->setColLower(cand.var, cand.floor_val + 1.);
    }
    solver->resolve();
    status = lpStatus(solver);
    if (status == 0) { obj = solver->getObjValue(); }
    solver->setColLower(cand.var, old_lb);
    solver->setColUpper(cand.var, old_ub);
  } else {
    const int new_row = solver->getNumRows();
    const OsiRowCut row = makeSplitRow(cand.ind, cand.coeff, side,
        (side == 0) ? cand.floor_val : cand.floor_val + 1., solver->getInfinity());
    solver->applyRowCuts(1, &row);
    solver->resolve();
    status = lpStatus(solver);
    if (status == 0) { obj = solver->getObjValue(); }
    solver->deleteRows(1, &new_row);
  }
  solver->setWarmStart(node_basis);
  return status;
} /* evaluateChild */

/// Minimum of (mult * pi) x over the original relaxation, rounded up to an integer (pi x is integer in integer-feasible points)
double directionLowerBound(const OsiSolverInterface* const origSolver, const SplitCandidate& d, const double mult) {
  OsiSolverInterface* solver = origSolver->clone();
  std::vector<double> obj(solver->getNumCols(), 0.);
  for (int i = 0; i < (int) d.ind.size(); i++) {
    obj[d.ind[i]] = mult * d.coeff[i];
  }
  solver->setObjective(obj.data());
  solver->setObjSense(1.);
  solver->setDblParam(OsiDblParam::OsiObjOffset, 0.);
  solver->resolve();
  double bd = -1. * solver->getInfinity();
  if (solver->isProvenOptimal()) {
    // Round up with a tolerance relative to the value, so that an LP value slightly above an integer is not rounded past it
    const double val = solver->getObjValue();
    bd = std::ceil(val - SPLIT_CHECK_EPS * std::max(1., std::abs(val)));
  }
  delete solver;
  return bd;
} /* directionLowerBound */
} /* anonymous namespace */

//<---***************** PUBLIC  **********************-->

GomoryBBDisjunction::GomoryBBDisjunction(const VPCParametersNamespace::VPCParameters& param) {
  initialize(NULL, &param);
} /* param constructor */

GomoryBBDisjunction::GomoryBBDisjunction(const GomoryBBDisjunction& source, const VPCParametersNamespace::VPCParameters& param) {
  initialize(&source, &param);
} /* copy & param constructor */

GomoryBBDisjunction::GomoryBBDisjunction() {
  initialize(NULL, NULL);
} /* default constructor */

GomoryBBDisjunction::GomoryBBDisjunction(const GomoryBBDisjunction& source) {
  initialize(&source, NULL);
} /* copy constructor */

GomoryBBDisjunction::~GomoryBBDisjunction() {
} /* destructor */

GomoryBBDisjunction& GomoryBBDisjunction::operator=(const GomoryBBDisjunction& source) {
  if (this != &source) {
    initialize(&source, NULL);
  }
  return *this;
} /* assignment operator */

GomoryBBDisjunction* GomoryBBDisjunction::clone() const {
  return new GomoryBBDisjunction(*this);
} /* clone */

/** @details Set up the disjunction class as new (except the timer pointer, and do not reset params) */
void GomoryBBDisjunction::setupAsNew() {
  PartialBBDisjunction::setupAsNew();
  this->gomory_data.initialize();
} /* setupAsNew */

/**
 * @details Builds the tree described in the class documentation on a copy of \p si, which is assumed
 * to be a minimization problem that has been solved to optimality.
 * @returns a DisjExitReason for whether we were successful at generating the disjunction
 */
DisjExitReason GomoryBBDisjunction::prepareDisjunction(const OsiSolverInterface* const si) {
  // Reset the information from a previous disjunction, but keep the id set by the caller
  const int old_id = this->id;
  setupAsNew();
  this->id = old_id;
  const int max_leaves = this->params.get(intParam::DISJ_TERMS);
  if (max_leaves < 2) {
    return DisjExitReason::NO_DISJUNCTION_EXIT;
  }
  const int rule = this->params.get(intParam::PARTIAL_BB_GOMORY_SPLITS);
  const bool use_gomory_splits = (rule >= 2);
  const bool use_var_splits = (rule <= 2);
  const double AWAY = this->params.get(doubleParam::AWAY);
  const double EPS = this->params.get(doubleParam::EPS);
  const double timelimit = this->params.get(doubleParam::PARTIAL_BB_TIMELIMIT);
  const int num_cols = si->getNumCols();
  int num_strong = this->params.get(intParam::PARTIAL_BB_NUM_STRONG);
  if (num_strong == -1) {
    num_strong = num_cols;
  } else if (num_strong < 0) {
    num_strong = static_cast<int>(std::ceil(std::sqrt(num_cols)));
  } else if (num_strong == 0) {
    num_strong = 1; // no choice among variables: use the most fractional one
  }

  printf("## Generating partial branch-and-bound tree with up to %d terms (%s). ##\n", max_leaves,
      !use_gomory_splits ? "variable splits" : (use_var_splits ? "variable and Gomory splits" : "Gomory splits"));
  const std::string timer_name = CglVPC::VPCTimeStatsName[static_cast<int>(CglVPC::VPCTimeStats::DISJ_GEN_TIME)];
  if (timer) { timer->start_timer(timer_name); }
  const std::chrono::steady_clock::time_point start_time = std::chrono::steady_clock::now();

  // Original relaxation
  OsiSolverInterface* origSolver = si->clone();
  setLPSolverParameters(origSolver, params.get(VERBOSITY), std::numeric_limits<double>::max());
  origSolver->setHintParam(OsiDoPresolveInInitial, false);
  origSolver->setHintParam(OsiDoPresolveInResolve, false);
  if (!origSolver->isProvenOptimal()) {
    origSolver->initialSolve();
  }
  GomoryBBData& stats = this->gomory_data;
  stats.num_lps++;

  std::vector<SplitCandidate> directions; // distinct vectors pi of the general splits used
  std::map<std::string, int> direction_index;
  std::vector<TreeNode> leaves;

  // Solve the relaxation of a node from scratch; fills obj, basis and is_integral; returns the LP status
  auto solveNode = [&](TreeNode& node, const CoinWarmStart* const start_basis, std::vector<double>* sol) {
    OsiSolverInterface* solver = origSolver->clone();
    applyNode(solver, node, directions);
    if (start_basis) { solver->setWarmStart(start_basis); }
    solver->resolve();
    stats.num_lps++;
    const bool is_optimal = checkSolverOptimality(solver, false);
    const int status = is_optimal ? 0 : (solver->isProvenPrimalInfeasible() ? 1 : 2);
    if (status == 0) {
      node.obj = solver->getObjValue();
      if (node.basis) { delete node.basis; }
      node.basis = solver->getWarmStart();
      const double* x = solver->getColSolution();
      node.is_integral = true;
      for (int col = 0; col < num_cols && node.is_integral; col++) {
        if (si->isInteger(col) && std::abs(x[col] - std::floor(x[col] + 0.5)) > EPS) {
          node.is_integral = false;
        }
      }
      if (sol) { sol->assign(x, x + num_cols); }
    }
    delete solver;
    return status;
  };

  DisjExitReason exit_reason = DisjExitReason::SUCCESS_EXIT;
  bool unsolved_child = false; // whether the relaxation of a child could not be solved, in which case no disjunction is returned
  {
    TreeNode root_node;
    if (solveNode(root_node, NULL, NULL) != 0) {
      if (root_node.basis) { delete root_node.basis; }
      delete origSolver;
      if (timer) { timer->end_timer(timer_name); }
      return DisjExitReason::NO_DISJUNCTION_EXIT;
    }
    this->root_obj = root_node.obj;
    leaves.push_back(root_node);
  }

  int num_expansions = 0;
  bool is_first_branching = true;
  while ((int) leaves.size() < max_leaves && num_expansions < MAX_EXPANSIONS_PER_LEAF * max_leaves) {
    if (std::chrono::duration<double>(std::chrono::steady_clock::now() - start_time).count() > timelimit) {
      break;
    }

    // Node selection: smallest objective value
    int best_leaf = 0;
    for (int i = 1; i < (int) leaves.size(); i++) {
      if (leaves[i].obj < leaves[best_leaf].obj) { best_leaf = i; }
    }
    if (leaves[best_leaf].is_integral) {
      exit_reason = DisjExitReason::OPTIMAL_SOLUTION_FOUND_EXIT;
      break;
    }
    if (!leaves[best_leaf].can_branch) {
      break; // the bound of the disjunction cannot be improved further
    }
    num_expansions++;

    // Set up the relaxation of the node
    TreeNode& node = leaves[best_leaf];
    OsiSolverInterface* solver = origSolver->clone();
    applyNode(solver, node, directions);
    solver->setWarmStart(node.basis);
    solver->resolve();
    stats.num_lps++;
    if (!checkSolverOptimality(solver, false)) {
      node.can_branch = false;
      delete solver;
      continue;
    }
    enableFactorization(solver, EPS);
    const std::vector<double> x(solver->getColSolution(), solver->getColSolution() + num_cols);
    const double node_obj = solver->getObjValue();

    // Candidates: the most fractional integer variables
    std::vector<std::pair<double, int> > frac_vars;
    for (int col = 0; col < num_cols; col++) {
      if (!si->isInteger(col)) { continue; }
      const double frac = x[col] - std::floor(x[col]);
      if (frac > AWAY && frac < 1. - AWAY) {
        frac_vars.push_back(std::make_pair(std::abs(frac - 0.5), col));
      }
    }
    std::stable_sort(frac_vars.begin(), frac_vars.end(),
        [](const std::pair<double, int>& a, const std::pair<double, int>& b) { return a.first < b.first; });
    if ((int) frac_vars.size() > num_strong) {
      frac_vars.resize(num_strong);
    }

    std::vector<SplitCandidate> candidates;
    std::vector<int> row_of_var;
    if (use_gomory_splits && !frac_vars.empty()) {
      std::vector<int> basics(solver->getNumRows());
      solver->getBasics(basics.data());
      row_of_var.assign(num_cols, -1);
      for (int row = 0; row < (int) basics.size(); row++) {
        if (basics[row] < num_cols) { row_of_var[basics[row]] = row; }
      }
    }
    for (const std::pair<double, int>& fv : frac_vars) {
      const int col = fv.second;
      SplitCandidate gomory_cand;
      const bool has_gomory_split = use_gomory_splits && row_of_var[col] >= 0
          && computeGomorySplit(gomory_cand, solver, origSolver, col, row_of_var[col], x);
      if (use_var_splits || !has_gomory_split) {
        SplitCandidate var_cand;
        var_cand.var = col;
        var_cand.is_general = false;
        var_cand.floor_val = std::floor(x[col]);
        candidates.push_back(var_cand);
      }
      if (has_gomory_split) {
        candidates.push_back(gomory_cand);
      }
    }
    solver->disableFactorization();

    // Strong branching on all candidates, product score
    int best_cand = -1;
    double best_score = -1.;
    const double infeasible_gain = 1e6 * (1. + std::abs(node_obj));
    for (int cand_ind = 0; cand_ind < (int) candidates.size(); cand_ind++) {
      double obj_down = 0., obj_up = 0.;
      const int status_down = evaluateChild(obj_down, solver, candidates[cand_ind], 0, node.basis);
      const int status_up = evaluateChild(obj_up, solver, candidates[cand_ind], 1, node.basis);
      stats.num_lps += 2;
      if (status_down == 2 || status_up == 2) { continue; }
      const double gain_down = (status_down == 1) ? infeasible_gain : std::max(obj_down - node_obj, 0.);
      const double gain_up = (status_up == 1) ? infeasible_gain : std::max(obj_up - node_obj, 0.);
      const double score = std::max(gain_down, 1e-6) * std::max(gain_up, 1e-6);
      if (best_cand < 0 || score > best_score * (1. + 1e-9)) {
        best_cand = cand_ind;
        best_score = score;
      }
    }
    delete solver;
    if (best_cand < 0) {
      node.can_branch = false;
      continue;
    }

    // Branch
    const SplitCandidate& cand = candidates[best_cand];
    int dir_ind = -1;
    stats.num_branchings++;
    if (cand.is_general) {
      std::string key;
      int max_coeff = 0;
      for (int i = 0; i < (int) cand.ind.size(); i++) {
        key += std::to_string(cand.ind[i]) + ":" + std::to_string(static_cast<int>(cand.coeff[i])) + ",";
        max_coeff = std::max(max_coeff, static_cast<int>(std::abs(cand.coeff[i])));
      }
      std::map<std::string, int>::const_iterator it = direction_index.find(key);
      if (it == direction_index.end()) {
        dir_ind = directions.size();
        direction_index[key] = dir_ind;
        directions.push_back(cand);
      } else {
        dir_ind = it->second;
      }
      stats.num_gomory_branchings++;
      stats.total_split_support += cand.ind.size();
      stats.max_split_coeff = std::max(stats.max_split_coeff, max_coeff);
    }
    if (is_first_branching) {
      this->root.var = cand.is_general ? -1 : cand.var;
      this->root.val = cand.is_general ? cand.floor_val : x[cand.var];
      is_first_branching = false;
    }

    const TreeNode parent = node; // shares the basis pointer with the entry of leaves, which is removed below
    leaves.erase(leaves.begin() + best_leaf);
    for (int side = 0; side <= 1; side++) {
      TreeNode child = parent;
      child.basis = NULL;
      child.depth = parent.depth + 1;
      child.can_branch = true;
      const double new_val = (side == 0) ? cand.floor_val : cand.floor_val + 1.;
      bool found = false;
      if (!cand.is_general) {
        const int which_bound = (side == 0) ? 1 : 0;
        for (int i = 0; i < (int) child.var.size() && !found; i++) {
          if (child.var[i] == cand.var && child.bound[i] == which_bound) {
            child.value[i] = new_val; // tighter than the earlier change of this bound
            found = true;
          }
        }
        if (!found) {
          child.var.push_back(cand.var);
          child.bound.push_back(which_bound);
          child.value.push_back(new_val);
        }
      } else {
        for (int i = 0; i < (int) child.dir.size() && !found; i++) {
          if (child.dir[i] == dir_ind && child.side[i] == side) {
            child.rhs[i] = new_val; // tighter than the earlier inequality with this direction
            found = true;
          }
        }
        if (!found) {
          child.dir.push_back(dir_ind);
          child.side.push_back(side);
          child.rhs.push_back(new_val);
        }
      }
      const int status = solveNode(child, parent.basis, NULL);
      if (status == 0) {
        leaves.push_back(child);
        if (parent.depth == 0) {
          double& bound = (side == 0) ? this->root.boundD : this->root.boundU;
          bound = child.obj;
        }
      } else {
        if (child.basis) { delete child.basis; }
        stats.num_infeasible_children++;
        if (status == 2) {
          // Without this child the leaves may not cover all integer-feasible points
          unsolved_child = true;
        }
      }
    }
    if (parent.basis) { delete parent.basis; }
    if (unsolved_child || leaves.empty()) { break; }
  } // main loop
  if (unsolved_child) {
    warning_msg(warnstring,
        "GomoryBBDisjunction: relaxation of a child could not be solved to optimality or proven infeasible; no disjunction is returned.\n");
    exit_reason = DisjExitReason::UNKNOWN;
  }
  stats.num_directions = directions.size();

  // Optimal solution found: the node with the smallest objective value is integer-feasible
  if (exit_reason == DisjExitReason::OPTIMAL_SOLUTION_FOUND_EXIT) {
    int best_leaf = 0;
    for (int i = 1; i < (int) leaves.size(); i++) {
      if (leaves[i].obj < leaves[best_leaf].obj) { best_leaf = i; }
    }
    std::vector<double> sol;
    TreeNode tmp = leaves[best_leaf];
    tmp.basis = NULL;
    if (solveNode(tmp, leaves[best_leaf].basis, &sol) == 0) {
      this->integer_sol = sol;
      this->integer_obj = tmp.obj;
      this->best_obj = tmp.obj;
      this->worst_obj = tmp.obj;
    } else {
      exit_reason = DisjExitReason::UNKNOWN;
    }
    if (tmp.basis) { delete tmp.basis; }
  }

  // Lower bounds over the original relaxation for the two sides of each direction
  std::vector<double> dir_lb_up(directions.size(), 0.), dir_lb_down(directions.size(), 0.);
  std::vector<bool> dir_used(directions.size(), false);
  if (exit_reason == DisjExitReason::SUCCESS_EXIT) {
    for (const TreeNode& leaf : leaves) {
      for (const int d : leaf.dir) { dir_used[d] = true; }
    }
    for (int d = 0; d < (int) directions.size(); d++) {
      if (!dir_used[d]) { continue; }
      dir_lb_up[d] = directionLowerBound(origSolver, directions[d], 1.);
      dir_lb_down[d] = directionLowerBound(origSolver, directions[d], -1.);
      stats.num_lps += 2;
    }
  }

  // Save the leaves as the terms of the disjunction
  if (exit_reason == DisjExitReason::SUCCESS_EXIT) {
    this->terms.reserve(leaves.size());
    for (TreeNode& leaf : leaves) {
      DisjunctiveTerm term;
      term.obj = leaf.obj;
      term.is_feasible = true;
      term.changed_var = leaf.var;
      term.changed_bound = leaf.bound;
      term.changed_value = leaf.value;
      term.basis = leaf.basis->clone();
      std::vector<std::vector<int> > termIndices;
      std::vector<std::vector<double> > termCoeff;
      std::vector<double> termRHS;
      for (int i = 0; i < (int) leaf.var.size(); i++) {
        const double mult = (leaf.bound[i] <= 0) ? 1. : -1.;
        termIndices.push_back(std::vector<int>(1, leaf.var[i]));
        termCoeff.push_back(std::vector<double>(1, mult));
        termRHS.push_back(mult * leaf.value[i]);
      }
      for (int i = 0; i < (int) leaf.dir.size(); i++) {
        const SplitCandidate& d = directions[leaf.dir[i]];
        const OsiRowCut row = makeSplitRow(d.ind, d.coeff, leaf.side[i], leaf.rhs[i], si->getInfinity());
        term.ineqs.push_back(row);
        term.ineqs_lb.push_back((leaf.side[i] == 1) ? dir_lb_up[leaf.dir[i]] : dir_lb_down[leaf.dir[i]]);
        termIndices.push_back(d.ind);
        termCoeff.push_back(std::vector<double>(row.row().getElements(), row.row().getElements() + d.ind.size()));
        termRHS.push_back(row.lb());
      }
      Disjunction::setCgsName(this->name, termIndices.size(), termIndices, termCoeff, termRHS, false);
      this->terms.push_back(term);
      this->updateObjValue(leaf.obj);
      this->data.min_node_depth = std::min(this->data.min_node_depth, leaf.depth);
      this->data.max_node_depth = std::max(this->data.max_node_depth, leaf.depth);
    }
    this->num_terms = this->terms.size();
    if (this->num_terms < 2) {
      exit_reason = (this->num_terms == 1) ? DisjExitReason::TOO_FEW_TERMS_EXIT : DisjExitReason::NO_DISJUNCTION_EXIT;
    }
  }
  this->data.num_nodes_on_tree = leaves.size();
  this->data.num_partial_bb_nodes = stats.num_branchings;
  this->data.num_pruned_nodes = stats.num_infeasible_children;

  for (TreeNode& leaf : leaves) {
    if (leaf.basis) { delete leaf.basis; }
    leaf.basis = NULL;
  }
  delete origSolver;

  printf("GomoryBBDisjunction::prepareDisjunction: Finished generating partial branch-and-bound tree with %d terms", this->num_terms);
  if (timer) {
    timer->end_timer(timer_name);
    printf(" (%.3f seconds)", timer->get_time(timer_name));
  }
  printf("\n");
  printf("GomoryBBDisjunction: branchings = %d, on Gomory splits = %d, directions = %d, avg split support = %.2f, max split coeff = %d, infeasible children = %d, LPs = %d\n",
      stats.num_branchings, stats.num_gomory_branchings, stats.num_directions,
      (stats.num_gomory_branchings > 0) ? (double) stats.total_split_support / stats.num_gomory_branchings : 0.,
      stats.max_split_coeff, stats.num_infeasible_children, stats.num_lps);

  return exit_reason;
} /* prepareDisjunction */

//<---***************** PROTECTED  **********************-->

void GomoryBBDisjunction::initialize(const GomoryBBDisjunction* const source,
    const VPCParametersNamespace::VPCParameters* const params) {
  PartialBBDisjunction::initialize(source, params);
  if (source != NULL) {
    this->gomory_data = source->gomory_data;
  } else {
    this->gomory_data.initialize();
  }
} /* initialize */

PartialBBDisjunction* newPartialBBDisjunction(const VPCParametersNamespace::VPCParameters& params) {
  if (params.get(intParam::PARTIAL_BB_GOMORY_SPLITS) > 0) {
    return new GomoryBBDisjunction(params);
  }
  return new PartialBBDisjunction(params);
} /* newPartialBBDisjunction */
