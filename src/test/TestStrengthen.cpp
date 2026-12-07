/**
 * @file TestStrengthen.cpp
 * @brief Tests of Farkas certificates of VPCs (strengthen.hpp, verify.hpp) and of monoidal strengthening from them
 *
 * VPCs are generated through the library, as main.cpp does for the first round with default settings
 * (CglVPC::generateCuts on the LP relaxation, with -d terms).
 * For every cut and every feasible term, the certificate must rebuild the cut's coefficients
 * and imply a right-hand side at least the cut's.
 * The strengthened cuts must be at least as strong as the originals on the variable bounds (hence on the LP relaxation)
 * and must not remove the MILP optimum (data/ip_obj.csv; Cbc finds an optimal solution in the test).
 */
#include <algorithm> // max, min
#include <cmath> // abs
#include <fstream>
#include <map>
#include <memory> // unique_ptr
#include <string>
#include <tuple>
#include <vector>

#include "catch.hpp"
#include "TestUtility.hpp"

#include <OsiCuts.hpp>
#include <OsiRowCut.hpp>
#include <OsiSolverInterface.hpp>
#ifdef USE_CBC
#include <CbcModel.hpp>
#endif

#include "CglVPC.hpp"
#include "Disjunction.hpp"
#include "SolverHelper.hpp" // initializeSolver, checkSolverOptimality
#include "VPCParameters.hpp"
#include "strengthen.hpp"
#include "verify.hpp"

namespace {

/// The LP relaxation of an instance, VPCs generated from it, and the disjunction they came from
struct GeneratedVPCs {
  std::unique_ptr<OsiSolverInterface> solver; ///< LP relaxation (solved), as passed to CglVPC::generateCuts
  OsiCuts cuts;                               ///< cuts from one round of CglVPC
  std::unique_ptr<Disjunction> disj;          ///< copy of the generator's disjunction
};

/// Read \p instance (in data/instances/original/miplib2), solve its LP relaxation, and generate one round of VPCs with \p num_terms terms
void generateVPCs(GeneratedVPCs& out, const std::string& instance, const int num_terms) {
  const std::string filename = requireInstance(instance);
  OsiSolverInterface* solver = nullptr;
  initializeSolver(solver, filename, 0, 60., NULL);
  REQUIRE(solver != nullptr);
  out.solver.reset(solver);
  solver->initialSolve();
  REQUIRE(checkSolverOptimality(solver, false));

  VPCParametersNamespace::VPCParameters params;
  params.set(VPCParametersNamespace::intParam::DISJ_TERMS, num_terms);
  CglVPC gen(params, 0);
  gen.generateCuts(*solver, out.cuts);
  REQUIRE(gen.disj() != nullptr);
  out.disj.reset(gen.disj()->clone());
} /* generateVPCs */

/// IP optimum of \p name from data/ip_obj.csv (lines "INSTANCE,IP OBJ,SET")
double readIPObj(const std::string& name) {
  const std::string path = testProjDir() + "/data/ip_obj.csv";
  std::ifstream file(path);
  if (!file) {
    FAIL("Cannot read " << path);
  }
  std::string line;
  const std::string prefix = name + ",";
  while (std::getline(file, line)) {
    if (line.compare(0, prefix.size(), prefix) == 0) {
      const std::string rest = line.substr(prefix.size());
      return std::stod(rest.substr(0, rest.find(',')));
    }
  }
  FAIL("No IP objective for " << name << " in " << path);
  return 0.;
} /* readIPObj */

/// Dense coefficients of \p cut
std::vector<double> denseCoeff(const OsiRowCut& cut, const int num_cols) {
  std::vector<double> coeff(num_cols, 0.);
  const CoinPackedVector& row = cut.row();
  for (int k = 0; k < row.getNumElements(); k++) {
    coeff[row.getIndices()[k]] = row.getElements()[k];
  }
  return coeff;
} /* denseCoeff */

/// Tolerance for comparing coefficients of a cut: 1e-6 times the largest absolute coefficient (at least 1)
double coeffTolerance(const std::vector<double>& coeff) {
  double max_abs = 1.;
  for (const double c : coeff) {
    max_abs = std::max(max_abs, std::abs(c));
  }
  return 1e-6 * max_abs;
} /* coeffTolerance */

/// Check that certificate \p v of term \p term_ind gives the coefficients of \p cut and a right-hand side at least the cut's
void checkCertificate(const OsiRowCut& cut, const TermCutCertificate& v, const int term_ind,
    const Disjunction* const disj, const OsiSolverInterface* const solver) {
  const int num_cols = solver->getNumCols();
  const std::vector<double> coeff = denseCoeff(cut, num_cols);
  const double tol = coeffTolerance(coeff);
  REQUIRE((int) v.size() == getBoundMultiplierIndex(disj, term_ind, solver->getNumRows(), num_cols));

  std::vector<double> alpha;
  getCutFromCertificate(alpha, v, term_ind, disj, solver);
  REQUIRE((int) alpha.size() == num_cols);
  double max_diff = 0.;
  for (int col = 0; col < num_cols; col++) {
    max_diff = std::max(max_diff, std::abs(alpha[col] - coeff[col]));
  }
  INFO("term " << term_ind << ": max |alpha - certificate coefficients| = " << max_diff << ", tolerance " << tol);
  CHECK(max_diff <= tol);

  int num_errors = 0;
  double total_diff = 0.;
  checkCut(num_errors, total_diff, coeff, v, term_ind, disj, solver);
  CHECK(num_errors == 0);

  const double beta = cut.lb();
  const double rhs = getRhsFromCertificate(v, term_ind, disj, solver);
  INFO("term " << term_ind << ": cut rhs " << beta << ", certificate rhs " << rhs);
  CHECK(rhs >= beta - 1e-6 * std::max(1., std::abs(beta)));
} /* checkCertificate */

/// Certificates of every cut for every term of \p disj; requires a certificate for every feasible term
void requireCertificates(std::vector<CutCertificate>& v, const OsiCuts& cuts,
    const Disjunction* const disj, const OsiSolverInterface* const solver, const std::string& label) {
  std::vector<std::vector<CertificateStatus> > status;
  const int num_certificates = getCertificatesForCuts(v, status, cuts, disj, solver);
  const int num_cuts = cuts.sizeRowCuts();
  const int num_terms = disj->terms.size();
  REQUIRE((int) v.size() == num_cuts);
  REQUIRE((int) status.size() == num_cuts);

  int num_feasible = 0;
  for (int t = 0; t < num_terms; t++) {
    num_feasible += disj->terms[t].is_feasible;
  }
  WARN(label << ": " << num_cuts << " cuts, " << num_terms << " terms (" << num_feasible << " feasible), "
      << disj->common_changed_var.size() << " common bound changes; " << num_certificates << " certificates");
  CHECK(num_certificates == num_cuts * num_feasible);

  for (int c = 0; c < num_cuts; c++) {
    for (int t = 0; t < num_terms; t++) {
      INFO(label << ": cut " << c << ", term " << t << ": " << certificateStatusName(status[c][t]));
      if (!disj->terms[t].is_feasible) {
        CHECK(status[c][t] == CertificateStatus::TERM_INFEASIBLE);
        CHECK(v[c][t].empty());
        continue;
      }
      REQUIRE(status[c][t] == CertificateStatus::SUCCESS);
      checkCertificate(cuts.rowCut(c), v[c][t], t, disj, solver);
    }
  }
} /* requireCertificates */

#ifdef USE_CBC
/// Solve the MILP in \p solver, with \p cuts added as rows, with Cbc; returns an optimal solution
std::vector<double> solveMILP(const OsiSolverInterface* const solver, const OsiCuts* const cuts, double& obj) {
  std::unique_ptr<OsiSolverInterface> copy(solver->clone());
  if (cuts) {
    copy->applyCuts(*cuts);
  }
  CbcModel model(*copy);
  model.setLogLevel(0);
  model.messageHandler()->setLogLevel(0);
  model.solver()->messageHandler()->setLogLevel(0);
  model.branchAndBound();
  REQUIRE(model.isProvenOptimal());
  REQUIRE(model.bestSolution() != nullptr);
  obj = model.getObjValue();
  return std::vector<double>(model.bestSolution(), model.bestSolution() + solver->getNumCols());
} /* solveMILP */
#endif

/// LP relaxation value of \p solver with \p cuts added
double lpBoundWithCuts(const OsiSolverInterface* const solver, const OsiCuts& cuts) {
  std::unique_ptr<OsiSolverInterface> copy(solver->clone());
  copy->applyCuts(cuts);
  copy->resolve();
  REQUIRE(checkSolverOptimality(copy.get(), false));
  return copy->getObjValue();
} /* lpBoundWithCuts */

/**
 * The strengthened cut implies the original on the box of variable bounds (so on the LP relaxation):
 * with delta = str - orig, max { delta x : lb <= x <= ub } <= str_rhs - orig_rhs.
 */
void checkDominates(const OsiRowCut& str, const OsiRowCut& orig, const OsiSolverInterface* const solver) {
  const int num_cols = solver->getNumCols();
  const std::vector<double> a = denseCoeff(orig, num_cols);
  const std::vector<double> b = denseCoeff(str, num_cols);
  double max_delta_x = 0.;
  for (int col = 0; col < num_cols; col++) {
    const double delta = b[col] - a[col];
    if (delta == 0.) continue;
    if (!solver->isInteger(col)) {
      FAIL_CHECK("coefficient of continuous variable " << col << " changed from " << a[col] << " to " << b[col]);
    }
    const double bd = (delta > 0) ? solver->getColUpper()[col] : solver->getColLower()[col];
    REQUIRE(std::abs(bd) < solver->getInfinity());
    max_delta_x += delta * bd;
  }
  const double drhs = str.lb() - orig.lb();
  INFO("max delta x over the bounds " << max_delta_x << ", rhs change " << drhs);
  CHECK(max_delta_x <= drhs + 1e-6 * std::max(1., std::abs(orig.lb())));
} /* checkDominates */

/// Certificates, then monoidal strengthening, of VPCs on \p instance with \p num_terms terms
void checkCertificatesAndStrengthening(const std::string& instance, const std::string& name, const int num_terms) {
  GeneratedVPCs gen;
  generateVPCs(gen, instance, num_terms);
  const std::string label = name + " -d " + std::to_string(num_terms);
  REQUIRE(gen.cuts.sizeRowCuts() > 0);
  REQUIRE(gen.disj->terms.size() >= 2);
  const OsiSolverInterface* const solver = gen.solver.get();
  const Disjunction* const disj = gen.disj.get();

  std::vector<CutCertificate> v;
  requireCertificates(v, gen.cuts, disj, solver, label);

  // The one-pair path gives the same certificate for the last cut on the first feasible term
  {
    const int c = gen.cuts.sizeRowCuts() - 1;
    int t = 0;
    while (t < (int) disj->terms.size() && !disj->terms[t].is_feasible) { t++; }
    REQUIRE(t < (int) disj->terms.size());
    const CoinPackedVector& lhs = gen.cuts.rowCut(c).row();
    TermCutCertificate vt;
    REQUIRE(getCertificateForTerm(vt, lhs.getNumElements(), lhs.getIndices(), lhs.getElements(), solver, disj, t)
        == CertificateStatus::SUCCESS);
    checkCertificate(gen.cuts.rowCut(c), vt, t, disj, solver);
  }

  // Monoidal strengthening
  // (strengthenCuts skips a disjunction that recorded an integer solution, so call strengthenCut per cut)
  OsiCuts str_cuts;
  int num_cuts_changed = 0, num_coeffs_changed = 0;
  for (int c = 0; c < gen.cuts.sizeRowCuts(); c++) {
    const OsiRowCut& cut = gen.cuts.rowCut(c);
    std::vector<double> str_coeff;
    double str_rhs = 0.;
    const int num_str = strengthenCut(str_coeff, str_rhs, cut.row().getNumElements(), cut.row().getIndices(),
        cut.row().getElements(), cut.lb(), disj, v[c], solver);
    CHECK(num_str >= 0);
    OsiRowCut str_cut = cut;
    if (num_str > 0) {
      CoinPackedVector row;
      for (int col = 0; col < (int) str_coeff.size(); col++) {
        if (str_coeff[col] != 0.) {
          row.insert(col, str_coeff[col]);
        }
      }
      str_cut.setRow(row);
      str_cut.setLb(str_rhs);
      num_cuts_changed++;
      num_coeffs_changed += num_str;
    }
    INFO(label << ": cut " << c);
    checkDominates(str_cut, cut, solver);
    str_cuts.insert(str_cut);
  }
  if (disj->integer_sol.empty()) {
    OsiCuts wrapper_cuts = gen.cuts;
    std::vector<int> num_coeffs_str;
    CHECK(strengthenCuts(wrapper_cuts, v, disj, solver, NULL, &num_coeffs_str) == num_cuts_changed);
    for (int c = 0; c < wrapper_cuts.sizeRowCuts(); c++) {
      CHECK(wrapper_cuts.rowCut(c).lb() == Approx(str_cuts.rowCut(c).lb()).margin(1e-12));
    }
  }

  const double ip_obj = readIPObj(name);
  const double lp_orig = lpBoundWithCuts(solver, gen.cuts);
  const double lp_str = lpBoundWithCuts(solver, str_cuts);
  WARN(label << ": monoidal strengthening changed " << num_coeffs_changed << " coefficients in " << num_cuts_changed
      << " of " << gen.cuts.sizeRowCuts() << " cuts; LP bound with cuts " << lp_orig << ", with strengthened cuts " << lp_str
      << ", IP optimum " << ip_obj << (disj->integer_sol.empty() ? "" : " (disjunction recorded an integer solution)"));
  CHECK(lp_str >= lp_orig - 1e-6 * std::max(1., std::abs(lp_orig)));
  CHECK(lp_str <= ip_obj + 1e-6 * std::max(1., std::abs(ip_obj)));

#ifdef USE_CBC
  // No strengthened cut removes the optimal solution Cbc finds, and the MILP with the strengthened cuts has the same optimum
  double obj = 0.;
  const std::vector<double> sol = solveMILP(solver, NULL, obj);
  CHECK(obj == Approx(ip_obj).margin(1e-6));
  for (int c = 0; c < str_cuts.sizeRowCuts(); c++) {
    const OsiRowCut& cut = str_cuts.rowCut(c);
    double act = 0.;
    for (int k = 0; k < cut.row().getNumElements(); k++) {
      act += cut.row().getElements()[k] * sol[cut.row().getIndices()[k]];
    }
    INFO(label << ": strengthened cut " << c << ": activity at the IP solution " << act << ", rhs " << cut.lb());
    CHECK(act >= cut.lb() - 1e-6 * std::max(1., std::abs(cut.lb())));
  }
  double obj_with_cuts = 0.;
  solveMILP(solver, &str_cuts, obj_with_cuts);
  CHECK(obj_with_cuts == Approx(ip_obj).margin(1e-6));
#endif
} /* checkCertificatesAndStrengthening */

} // namespace

TEST_CASE("Certificates and strengthening of VPCs: bm23 -d 8", "[strengthen]") {
  checkCertificatesAndStrengthening("bm23.mps.gz", "bm23", 8);
}

TEST_CASE("Certificates and strengthening of VPCs: p0033 -d 8", "[strengthen]") {
  checkCertificatesAndStrengthening("p0033.mps.gz", "p0033", 8);
}

TEST_CASE("Certificates use the bound changes common to all terms", "[strengthen]") {
  // Keep the terms of the bm23 -d 8 disjunction that share their most frequent bound change, and move that change to the common changes:
  // the cuts stay valid for each kept term, and each certificate must now use the common row instead of a term row
  GeneratedVPCs gen;
  generateVPCs(gen, "bm23.mps.gz", 8);
  const OsiSolverInterface* const solver = gen.solver.get();
  const Disjunction* const disj = gen.disj.get();

  std::map<std::tuple<int, int, double>, int> count;
  for (const DisjunctiveTerm& term : disj->terms) {
    if (!term.is_feasible) continue;
    for (int i = 0; i < (int) term.changed_var.size(); i++) {
      count[std::make_tuple(term.changed_var[i], term.changed_bound[i], term.changed_value[i])]++;
    }
  }
  REQUIRE(!count.empty());
  auto best = count.begin();
  for (auto it = count.begin(); it != count.end(); ++it) {
    if (it->second > best->second) { best = it; }
  }
  REQUIRE(best->second >= 2);
  const int var = std::get<0>(best->first), bound = std::get<1>(best->first);
  const double value = std::get<2>(best->first);

  std::unique_ptr<Disjunction> sub(disj->clone());
  sub->terms.clear();
  for (const DisjunctiveTerm& term : disj->terms) {
    if (!term.is_feasible) continue;
    DisjunctiveTerm new_term(term);
    bool has_change = false;
    new_term.changed_var.clear();
    new_term.changed_bound.clear();
    new_term.changed_value.clear();
    for (int i = 0; i < (int) term.changed_var.size(); i++) {
      if (term.changed_var[i] == var && term.changed_bound[i] == bound && term.changed_value[i] == value) {
        has_change = true;
        continue;
      }
      new_term.changed_var.push_back(term.changed_var[i]);
      new_term.changed_bound.push_back(term.changed_bound[i]);
      new_term.changed_value.push_back(term.changed_value[i]);
    }
    if (has_change) {
      sub->terms.push_back(new_term);
    }
  }
  sub->num_terms = sub->terms.size();
  sub->common_changed_var.push_back(var);
  sub->common_changed_bound.push_back(bound);
  sub->common_changed_value.push_back(value);
  REQUIRE(sub->num_terms >= 2);

  std::vector<CutCertificate> v;
  requireCertificates(v, gen.cuts, sub.get(), solver, "bm23 -d 8 with one common bound change");

  // The common row is used by some certificate (it is a branching bound, so it is binding somewhere)
  const int common_row = solver->getNumRows() + (int) disj->common_changed_var.size();
  int num_nonzero = 0;
  for (const CutCertificate& vc : v) {
    for (const TermCutCertificate& vt : vc) {
      num_nonzero += !vt.empty() && std::abs(vt[common_row]) > 1e-9;
    }
  }
  WARN("Certificates with a nonzero multiplier on the added common bound change: " << num_nonzero);
  CHECK(num_nonzero > 0);
}

TEST_CASE("A certificate that does not give the cut is caught", "[strengthen]") {
  GeneratedVPCs gen;
  generateVPCs(gen, "bm23.mps.gz", 8);
  const OsiSolverInterface* const solver = gen.solver.get();
  const Disjunction* const disj = gen.disj.get();
  int t = 0;
  while (t < (int) disj->terms.size() && !disj->terms[t].is_feasible) { t++; }
  REQUIRE(t < (int) disj->terms.size());
  const OsiRowCut& cut = gen.cuts.rowCut(gen.cuts.sizeRowCuts() - 1);
  const CoinPackedVector& lhs = cut.row();
  TermCutCertificate vt;
  REQUIRE(getCertificateForTerm(vt, lhs.getNumElements(), lhs.getIndices(), lhs.getElements(), solver, disj, t)
      == CertificateStatus::SUCCESS);
  const std::vector<double> coeff = denseCoeff(cut, solver->getNumCols());

  SECTION("a changed coefficient") {
    std::vector<double> other = coeff;
    other[lhs.getIndices()[0]] += 1.;
    int num_errors = 0;
    double total_diff = 0.;
    checkCut(num_errors, total_diff, other, vt, t, disj, solver);
    CHECK(num_errors == 1);
    bool should_continue = true;
    CHECK(checkCutHelper(other, vt, t, disj, solver, NULL, &should_continue) == 1);
    CHECK_FALSE(should_continue);
  }

  SECTION("a multiplier on an infinite bound implies no right-hand side") {
    // Find a row with no upper (lower) bound and give it a negative (positive) multiplier
    int row = -1;
    double mult = 0.;
    for (int i = 0; i < solver->getNumRows() && row < 0; i++) {
      if (solver->getRowUpper()[i] >= solver->getInfinity()) { row = i; mult = -1.; }
      else if (solver->getRowLower()[i] <= -solver->getInfinity()) { row = i; mult = 1.; }
    }
    REQUIRE(row >= 0);
    TermCutCertificate bad = vt;
    bad[row] = mult;
    CHECK(getRhsFromCertificate(bad, t, disj, solver) == std::numeric_limits<double>::lowest());
  }
}
