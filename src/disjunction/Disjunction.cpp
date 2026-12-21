/**
 * @file Disjunction.cpp
 * @author A. M. Kazachkov
 * @date 2018-02-22
 */
#include "Disjunction.hpp"
#include <limits>
#include <cmath> // abs

#include "SolverHelper.hpp" // checkSolverOptimality
#include "utility.hpp" // error_msg, warning_msg, writeErrorToLogfile, stringValue
#include "VPCError.hpp" // fail

// Defining DisjunctiveTerm class
/** Default constructor */
DisjunctiveTerm::DisjunctiveTerm() {
  initialize(NULL);
} /* default constructor */

/** Copy constructor */
DisjunctiveTerm::DisjunctiveTerm(const DisjunctiveTerm& source) {
  initialize(&source);
} /* copy constructor */

/** Destructor */
DisjunctiveTerm::~DisjunctiveTerm() {
  clear();
} /* destructor */

/** Assignment operator */
DisjunctiveTerm& DisjunctiveTerm::operator=(const DisjunctiveTerm& source) {
  if (this != &source) {
    initialize(&source);
  }
  return *this;
} /* assignment operator */

/** Clone */
DisjunctiveTerm* DisjunctiveTerm::clone() const {
  return new DisjunctiveTerm(*this);
}

/**
 * Initialize members of DisjunctiveTerm
 * (copy from source when that is provided)
 */
void DisjunctiveTerm::initialize(const DisjunctiveTerm* const source) {
  if (source != NULL) {
    obj = source->obj;
    changed_var = source->changed_var;
    changed_bound = source->changed_bound;
    changed_value = source->changed_value;
    is_feasible = source->is_feasible;
    type = source->type;
    name = source->name;
#ifdef USE_COIN
    if (basis) {
      delete basis;
      basis = NULL;
    }
    if (source->basis) {
      basis = source->basis->clone();
    }
    if (basis_extended) {
      delete basis_extended;
      basis_extended = NULL;
    }
    if (source->basis_extended) {
      basis_extended = source->basis_extended->clone();
    }
    ineqs = source->ineqs;
#endif
  } else {
    clear();
    obj = std::numeric_limits<double>::max();
    changed_var.resize(0);
    changed_bound.resize(0);
    changed_value.resize(0);
    is_feasible = false;
    type = "";
    name = "";
#ifdef USE_COIN
    ineqs.resize(0);
#endif
  }
} /* initialize */

/**
 * Clear memory
 */
void DisjunctiveTerm::clear() {
#ifdef USE_COIN
  if (basis) {
    delete basis;
    basis = NULL;
  }
  if (basis_extended) {
    delete basis_extended;
    basis_extended = NULL;
  }
#endif
} /* clear */

// Defining Disjunction class
/****************** PUBLIC  **********************/
/** Default constructor */
Disjunction::Disjunction() {
  initialize();
} /* default constructor */

/** Copy constructor */
Disjunction::Disjunction(const Disjunction& source) {
  initialize(&source);
} /* copy constructor */

/** Destructor */
Disjunction::~Disjunction() {
  for (auto& term : this->terms) {
    term.clear();
  }
} /* destructor */

/** Assignment operator */
Disjunction& Disjunction::operator=(const Disjunction& source) {
  if (this != &source) {
    initialize(&source);
  }
  return *this;
} /* assignment operator */

/** Set up the disjunction class as new */
void Disjunction::setupAsNew() {
  this->id = -1;
  this->name = "";
  this->best_obj = std::numeric_limits<double>::max();
  this->worst_obj = std::numeric_limits<double>::lowest();
  this->integer_obj = std::numeric_limits<double>::max();
  this->integer_sol.resize(0);
  this->common_changed_bound.resize(0);
  this->common_changed_value.resize(0);
  this->common_changed_var.resize(0);
  this->root_obj = std::numeric_limits<double>::max();
#ifdef USE_COIN
  this->common_ineqs.resize(0);
#endif
  this->num_terms = 0;
  this->num_pruned_terms = 0;
  this->num_infeasible_terms = 0;
  this->built_as_full_tree = false;
  for (auto& term : this->terms)
    term.clear();
  this->terms.resize(0);
} /* setupAsNew */

#ifdef USE_COIN
/// Retrieve solver set up for disjunctive term (user responsibility to free this solver)
void Disjunction::getSolverForTerm(
    /// [out] solver that is created by this method, corresponding to the specified disjunctive term
    OsiSolverInterface*& termSolver,
    /// [in] term index
    const int term_ind,
    /// [in] original solver
    const OsiSolverInterface* const solver,
    /// [in] whether bounds should be changed or explicit constraints should be added (with rows added, the warm start is DisjunctiveTerm::basis_extended if set, else DisjunctiveTerm::basis as before)
    const bool shouldChangeBounds,
    /// [in] tolerance for reconstructing disjunctive term solution
    const double DIFFEPS,
    /// [in] logfile for error printing
    FILE* logfile,
    /// [in] whether the term is a parameterization of the original term (e.g., on a problem with a changed right-hand side);
    /// then \p termSolver is returned after the resolve whatever its status, and the caller checks the status and objective value
    const bool parameterized,
    /// [in] whether to delete \p termSolver (and set it to nullptr) when the term is not proven optimal; if false, \p termSolver is returned and the caller checks its status
    const bool deleteInfeasibleBaseInstance) const {
  termSolver = solver->clone();
  const DisjunctiveTerm* const term = &(this->terms[term_ind]);

  for (int i = 0; i < (int) this->common_changed_var.size(); i++) {
    const int col = this->common_changed_var[i];
    const double coeff = (this->common_changed_bound[i] <= 0) ? 1. : -1.;
    const double val = this->common_changed_value[i];
    if (shouldChangeBounds) {
      if (this->common_changed_bound[i] <= 0) {
        termSolver->setColLower(col, val);
      } else {
        termSolver->setColUpper(col, val);
      }
    } else {
      termSolver->addRow(1, &col, &coeff, coeff * val, solver->getInfinity());
    }
  } // loop over changed vars in common across terms

  // Inequalities valid for every term, as CglVPC::initializeSolverWithRootChanges adds them (#98)
  for (int i = 0; i < (int) this->common_ineqs.size(); i++) {
    termSolver->applyRowCuts(1, &(this->common_ineqs[i]));
  }

  for (int i = 0; i < (int) term->changed_var.size(); i++) {
    const int col = term->changed_var[i];
    const double coeff = (term->changed_bound[i] <= 0) ? 1. : -1.;
    const double val = term->changed_value[i];
    if (shouldChangeBounds) {
      if (term->changed_bound[i] <= 0) {
        termSolver->setColLower(col, val);
      } else {
        termSolver->setColUpper(col, val);
      }
    } else {
      termSolver->addRow(1, &col, &coeff, coeff * val, solver->getInfinity());
    }
  } // loop over changed vars in term

  const int curr_num_added_ineqs = term->ineqs.size();
  for (int i = 0; i < curr_num_added_ineqs; i++) {
    const OsiRowCut* currCut = &term->ineqs[i];
    termSolver->applyRowCuts(1, currCut); // hopefully this works
  }

  // Set the warm start that matches how the term's constraints were applied;
  // with rows added and no basis_extended, use basis as before (the solver resizes it)
  const CoinWarmStart* const termBasis = shouldChangeBounds ? term->basis
    : (term->basis_extended ? term->basis_extended : term->basis);
  if (termBasis && !(termSolver->setWarmStart(termBasis))) {
    error_msg(errorstring,
        "Disjunction %d: Warm start information not accepted for term %d/%d.\n", this->id, term_ind+1, this->num_terms);
    writeErrorToLog(errorstring, logfile);
    fail(errorstring, true);
  }

  // Resolve and check the objective matches
#ifdef TRACE
  printf("Disjunction %d: Solving for term %d/%d.\n", this->id, term_ind+1, this->num_terms);
#endif
  termSolver->resolve();
  const bool calcAndFeasTerm = checkSolverOptimality(termSolver, true);

  // A parameterized term need not have the stored objective value; the caller checks the status
  if (parameterized) {
    return;
  }

  if (!calcAndFeasTerm) {
    printf("Disjunction %d: Term %d/%d is not proven optimal. Exiting from this term.\n", this->id, term_ind+1, this->num_terms);
    if (deleteInfeasibleBaseInstance) {
      delete termSolver;
      termSolver = nullptr;
    }
    return;
  }

  // Check against objective value, if provided by user
  if (!isInfinity(term->obj)) {
    // Sometimes we run into a few issues getting the ``right'' value
    if (!isVal(termSolver->getObjValue(), term->obj, DIFFEPS)) {
      termSolver->resolve();
    }
    if (!isVal(termSolver->getObjValue(), term->obj, DIFFEPS)) {
      const double ratio = objectiveMismatchRatio(termSolver->getObjValue(), term->obj, DIFFEPS);
      // Allow it to be up to 3% off without causing an error
      if (greaterThanVal(ratio, 1.03)) {
        error_msg(errorstring,
            "Disjunction %d: Objective at disjunctive term %d/%d is incorrect. Before, it was %s, now it is %s.\n",
            this->id, term_ind+1, this->num_terms, stringValue(term->obj, "%1.3f").c_str(),
            stringValue(termSolver->getObjValue(), "%1.3f").c_str());
        writeErrorToLog(errorstring, logfile);
        fail(errorstring, true);
      } else {
        warning_msg(warnstring,
            "Disjunction %d: Objective at disjunctive term %d/%d is incorrect. Before, it was %s, now it is %s.\n",
            this->id, term_ind+1, this->num_terms, stringValue(term->obj, "%1.3f").c_str(),
            stringValue(termSolver->getObjValue(), "%1.3f").c_str());
      }
  }
  
#ifdef TRACE
    std::string commonName;
    const int curr_num_changed_bounds = term->changed_var.size();
    std::vector < std::vector<int> > termIndices(curr_num_changed_bounds);
    std::vector < std::vector<double> > termCoeff(curr_num_changed_bounds);
    std::vector<double> termRHS(curr_num_changed_bounds);
    for (int i = 0; i < curr_num_changed_bounds; i++) {
      const int col = term->changed_var[i];
      const double coeff = (term->changed_bound[i] <= 0) ? 1. : -1.;
      const double val = term->changed_value[i];
      termIndices[i].resize(1, col);
      termCoeff[i].resize(1, coeff);
      termRHS[i] = coeff * val;
    }
    Disjunction::setCgsName(commonName, curr_num_changed_bounds, termIndices,
        termCoeff, termRHS, false);
    printf("Disjunction %d: Bounds changed: %s.\n", this->id, commonName.c_str());
#endif
  } // check that objective value matches
} /* getSolverForTerm */
#else
void Disjunction::getSolverForTerm(
    /// [in] term index
    const int term_ind) const {
  // This function left intentionally blank for now
} /* getSolverForTerm */
#endif // USE_COIN

/**
 * @details Append \p disjTermName to \p cgsName, adding a "V" if \p cgsName is nonempty (i.e., other terms are already present).
 */
void Disjunction::setCgsName(std::string& cgsName,
    const std::string& disjTermName) {
  if (disjTermName.empty()) {
    return;
  }
  if (!cgsName.empty()) {
    cgsName += " V ";
  }
  cgsName += "(";
  cgsName += disjTermName;
  cgsName += ")";
} /* setCgsName (given disj term name) */

/**
 * @details If \p append is true, then we are adding an inequality to a particular term,
 * so the last ")" is replaced by a ";" and the inequality given by \p termIndices, \p termCoeff, \p termRHS
 * is added, followed by a ")".
 *
 * If \p append is false, then we are adding a new disjunctive term, so if \p cgsName is nonempty,
 * then "V" is inserted before the inequality is added within a new set of parentheses.
 */
void Disjunction::setCgsName(std::string& cgsName, const int num_coeff,
    const int* const termIndices, const double* const termCoeff,
    const double termRHS, const bool append) {
  if (num_coeff == 0) {
    return;
  }
  if (!cgsName.empty()) {
    if (!append) {
      cgsName += " V ";
    } else {
      cgsName.resize(cgsName.size() - 1); // remove last ")"
      cgsName += "; ";
    }
  }
  cgsName += append ? "" : "(";
  const double EPS = 1e-7;
  for (int coeff_ind = 0; coeff_ind < num_coeff; coeff_ind++) {
    const double absCurrCoeff = std::abs(termCoeff[coeff_ind]);
    cgsName += (termCoeff[coeff_ind] > 0) ? "+" : "-";
    if (!(std::abs(absCurrCoeff - 1.) < EPS)) {
      if ((std::abs(absCurrCoeff - std::floor(absCurrCoeff)) < EPS)
          || (std::abs(absCurrCoeff - std::ceil(absCurrCoeff)) < EPS)) {
        cgsName += std::to_string(static_cast<int>(absCurrCoeff));
      } else {
        cgsName += std::to_string(absCurrCoeff);
      }
      cgsName += " ";
    }
    cgsName += "x";
    cgsName += std::to_string(termIndices[coeff_ind]);
  }
  cgsName += " >= ";

  if ((std::abs(termRHS - std::floor(termRHS)) < EPS)
      || (std::abs(termRHS - std::ceil(termRHS)) < EPS))
    cgsName += std::to_string(static_cast<int>(termRHS));
  else
    cgsName += std::to_string(termRHS);
  cgsName += ")";
} /* setCgsName (one ineq per term) */

/**
 * @details Adds a set of inequalties using #setCgsName(std::string&, const int, const int* const, const double* const, const double, const bool) called on each of the inequalities given by \p termIndices, \p termCoeff, and \p termRHS.
 */
void Disjunction::setCgsName(std::string& cgsName, const int num_ineq_per_term,
    const std::vector<std::vector<int> >& termIndices,
    const std::vector<std::vector<double> >& termCoeff,
    const std::vector<double>& termRHS, const bool append) {
  if (num_ineq_per_term == 0) {
    return;
  }
  if (!cgsName.empty()) {
    if (!append) {
      cgsName += " V ";
    } else {
      cgsName.resize(cgsName.size() - 1); // remove last ")"
      cgsName += "; ";
    }
  }
  cgsName += append ? "" : "(";
  for (int i = 0; i < num_ineq_per_term; i++) {
    setCgsName(cgsName, termIndices[i].size(), termIndices[i].data(),
        termCoeff[i].data(), termRHS[i], (i > 0));
  }
  cgsName += ")";
} /* setCgsName */

void Disjunction::updateObjValue(const double objVal) {
  if (objVal < this->best_obj) {
    this->best_obj = objVal;
  }
  if (objVal > this->worst_obj) {
    this->worst_obj = objVal;
  }
} /* updateObjValue */

/****************** PROTECTED **********************/

void Disjunction::initialize(const Disjunction* const source) {
  if (source != NULL) {
    this->id = source->id;
    this->name = source->name;
    this->best_obj = source->best_obj;
    this->worst_obj = source->worst_obj;
    this->integer_obj = source->integer_obj;
    this->integer_sol = source->integer_sol;
    this->common_changed_bound = source->common_changed_bound;
    this->common_changed_value = source->common_changed_value;
    this->common_changed_var = source->common_changed_var;
    this->root_obj = source->root_obj;
#ifdef USE_COIN
    this->common_ineqs = source->common_ineqs;
#endif
    this->num_terms = source->num_terms;
    this->num_pruned_terms = source->num_pruned_terms;
    this->num_infeasible_terms = source->num_infeasible_terms;
    this->built_as_full_tree = source->built_as_full_tree;
    for (auto& term : this->terms)
      term.clear();
    this->terms = source->terms;
  } else {
    setupAsNew();
  }
} /* initialize */

/****************** DisjuntionSet **********************/

DisjunctionSet::DisjunctionSet() {
  initialize(NULL);
} /* default constructor */

DisjunctionSet::DisjunctionSet(const DisjunctionSet& source) {
  initialize(&source);
} /* copy constructor */

DisjunctionSet::~DisjunctionSet() {
  // Free memory in disjunctions
  for (auto disj : disjunctions) {
    delete disj;
  }
  this->disjunctions.clear();
  this->disjunctions.resize(0);
} /* destructor */

DisjunctionSet& DisjunctionSet::operator=(const DisjunctionSet& source) {
  if (this != &source) {
    initialize(&source);
  }
  return *this;
} /* assignment operator */

DisjunctionSet *DisjunctionSet::clone() const
{
  return new DisjunctionSet(*this);
} /* clone */

void DisjunctionSet::setupAsNew() {
  this->disjunctions.resize(0);
  this->best_obj = std::numeric_limits<double>::max();
  this->best_obj_disj = -1;
  this->worst_obj = std::numeric_limits<double>::lowest();
  this->worst_obj_disj = -1;
  this->integer_obj = std::numeric_limits<double>::max();
  this->integer_obj_disj = -1;
  this->integer_sol.resize(0);
} /* setupAsNew */

#ifdef USE_COIN
DisjExitReason DisjunctionSet::prepareDisjunction(const OsiSolverInterface* const si) {
  // Prepare each disjunction in the list
  DisjExitReason exitReason = DisjExitReason::UNKNOWN;

  int disj_ind = 0;
  for (auto disj : disjunctions) {
    assert ( disj->id < 0 || disj->id == disj_ind );
    const DisjExitReason currExitReason = disj->prepareDisjunction(si);
    // A disjunction that failed for numerical reasons is skipped when generating cuts,
    // so it sets the exit reason only if it is the first one (the reason stays if all such disjunctions fail)
    if (currExitReason != DisjExitReason::NUMERICAL_ISSUES_EXIT || disj_ind == 0) {
      exitReason = currExitReason;
    }
    updateObjValue(disj, disj_ind);
    if (exitReason == DisjExitReason::OPTIMAL_SOLUTION_FOUND_EXIT) {
      break;
    }
    disj_ind++;
  }

  return exitReason;
} /* prepareDisjunction */
#else
DisjExitReason DisjunctionSet::prepareDisjunction() {
  // nop
} /* prepareDisjunction */
#endif // USE_COIN

void DisjunctionSet::updateObjValue(const Disjunction* const disj, const int disj_ind) {
  assert ( disj->id < 0 || disj_ind < 0 || disj->id == disj_ind );
  const int DISJ_ID_TO_USE = (disj_ind >= 0) ? disj_ind : disj->id;
  if (disj->best_obj < this->best_obj) {
    this->best_obj = disj->best_obj;
    this->best_obj_disj = DISJ_ID_TO_USE;
  }
  if (disj->worst_obj > this->worst_obj) {
    this->worst_obj = disj->worst_obj;
    this->worst_obj_disj = DISJ_ID_TO_USE;
  }
  if (disj->integer_obj < this->integer_obj) {
    this->integer_obj = disj->integer_obj;
    this->integer_obj_disj = DISJ_ID_TO_USE;
    if (disj->integer_sol.size() > 0) {
      this->integer_sol = disj->integer_sol;
    }
  }
} /* updateObjValue */

void DisjunctionSet::initialize(const DisjunctionSet* const source) {
  if (source != NULL) {
    this->disjunctions.resize(source->disjunctions.size());
    for (int i = 0; i < (int) source->disjunctions.size(); i++) {
      this->disjunctions[i] = source->disjunctions[i]->clone();
    }
    this->best_obj = source->best_obj;
    this->best_obj_disj = source->best_obj_disj;
    this->worst_obj = source->worst_obj;
    this->worst_obj_disj = source->worst_obj_disj;
    this->integer_obj = source->integer_obj;
    this->integer_obj_disj = source->integer_obj_disj;
    this->integer_sol = source->integer_sol;
  } else {
    this->setupAsNew();
  }
} /* initialize */