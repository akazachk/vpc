/**
 * @file TestCertificateReuse.cpp
 * @brief Tests of the certificate API for reusing a disjunction (plan v4, step P10b; issue #183)
 *
 * - #getTermSolverForCertificate with a warm start and with ignore_feasible_flag;
 * - the basis that determined each certificate (#getCertificate, #getCertificatesForCuts);
 * - #applyCertificate: the term cut that a stored certificate gives, without an LP;
 * - #combineTermCuts: one cut for all kept terms from one cut per term, using each term's own bounds, with a certificate per term;
 * - with USE_EIGEN, the Eigen certificate against the dual one.
 * Cuts are checked with the LP cut-validity check (P5, CutValidity.hpp) on every term.
 */
#include <algorithm> // max, min
#include <cmath> // abs
#include <limits>
#include <memory> // unique_ptr, shared_ptr
#include <random> // mt19937
#include <string>
#include <vector>

#include "catch.hpp"
#include "TestUtility.hpp"

#include <CoinPackedMatrix.hpp>
#include <CoinWarmStartBasis.hpp>
#include <OsiClpSolverInterface.hpp>
#include <OsiCuts.hpp>
#include <OsiRowCut.hpp>
#include <OsiSolverInterface.hpp>

#include "CglVPC.hpp"
#include "CutValidity.hpp"
#include "Disjunction.hpp"
#include "SolverHelper.hpp" // initializeSolver, checkSolverOptimality
#include "VPCParameters.hpp"
#include "strengthen.hpp"
#include "verify.hpp"

using namespace VPCParametersNamespace;

namespace {

/// The LP relaxation of an instance, VPCs generated from it, and the disjunction they came from
struct GeneratedCuts {
  std::unique_ptr<OsiSolverInterface> solver; ///< LP relaxation (solved), as passed to CglVPC::generateCuts
  OsiCuts cuts;                               ///< cuts from one round of CglVPC
  std::unique_ptr<Disjunction> disj;          ///< copy of the generator's disjunction
};

/// Read \p instance (a file in data/instances/original/miplib2, or test/...), solve its LP relaxation,
/// and generate one round of VPCs from a partial branch-and-bound tree with \p num_terms active leaves (the full tree, -F, if \p full)
void generateCuts(GeneratedCuts& out, const std::string& instance, const int num_terms, const bool full) {
  OsiSolverInterface* solver = nullptr;
  initializeSolver(solver, requireInstance(instance), 0, 60., NULL);
  REQUIRE(solver != nullptr);
  out.solver.reset(solver);
  solver->initialSolve();
  REQUIRE(checkSolverOptimality(solver, false));

  VPCParameters params;
  params.set(intParam::DISJ_TERMS, num_terms);
  params.set(intParam::PARTIAL_BB_KEEP_PRUNED_NODES, full ? 1 : 0);
  CglVPC gen(params, 0);
  gen.generateCuts(*solver, out.cuts);
  REQUIRE(gen.disj() != nullptr);
  out.disj.reset(gen.disj()->clone());
  REQUIRE(out.cuts.sizeRowCuts() > 0);
} /* generateCuts */

/// A disjunction given directly by its terms
class TermListDisjunction : public Disjunction {
public:
  TermListDisjunction() : Disjunction() {}
  TermListDisjunction(const TermListDisjunction& source) : Disjunction(source) {}
  Disjunction* clone() const override { return new TermListDisjunction(*this); }
  DisjExitReason prepareDisjunction(const OsiSolverInterface* const) override { return DisjExitReason::SUCCESS_EXIT; }
}; /* TermListDisjunction */

/// Copy of \p disj with only term \p term_ind
std::unique_ptr<Disjunction> singleTermDisjunction(const Disjunction* const disj, const int term_ind) {
  std::unique_ptr<Disjunction> copy(disj->clone());
  DisjunctiveTerm term = disj->terms[term_ind];
  copy->terms.clear();
  copy->terms.push_back(term);
  copy->num_terms = 1;
  return copy;
} /* singleTermDisjunction */

/// Dense coefficients of \p cut
std::vector<double> denseCoeff(const OsiRowCut& cut, const int num_cols) {
  std::vector<double> coeff(num_cols, 0.);
  const CoinPackedVector& row = cut.row();
  for (int k = 0; k < row.getNumElements(); k++) {
    coeff[row.getIndices()[k]] = row.getElements()[k];
  }
  return coeff;
} /* denseCoeff */

/// The cut alpha x >= beta (zero coefficients left out)
OsiRowCut makeCut(const std::vector<double>& alpha, const double beta) {
  CoinPackedVector row;
  for (int col = 0; col < (int) alpha.size(); col++) {
    if (alpha[col] != 0.) {
      row.insert(col, alpha[col]);
    }
  }
  OsiRowCut cut;
  cut.setRow(row);
  cut.setLb(beta);
  cut.setUb(std::numeric_limits<double>::max());
  return cut;
} /* makeCut */

/// Tolerance for comparing coefficients: 1e-6 times the largest absolute coefficient (at least 1)
double coeffTolerance(const std::vector<double>& coeff) {
  double max_abs = 1.;
  for (const double c : coeff) {
    max_abs = std::max(max_abs, std::abs(c));
  }
  return 1e-6 * max_abs;
} /* coeffTolerance */

/// Largest |a - b| over the entries
double maxDiff(const std::vector<double>& a, const std::vector<double>& b) {
  REQUIRE(a.size() == b.size());
  double diff = 0.;
  for (int i = 0; i < (int) a.size(); i++) {
    diff = std::max(diff, std::abs(a[i] - b[i]));
  }
  return diff;
} /* maxDiff */

/// P5: every cut in \p cuts is valid for every term of \p disj (on \p solver)
void requireValidOnTerms(const OsiSolverInterface* const solver, const Disjunction* const disj, const OsiCuts& cuts, const std::string& label) {
  CutValidityOptions options;
  options.check_disj_integer_sol = false;
  const CutValidityResult result = checkCutsOnDisjunction(solver, disj, cuts, options);
  INFO(label << ": " << result.toString());
  REQUIRE(result.passed());
} /* requireValidOnTerms */

/**
 * Check what #combineTermCuts returned for kept terms \p kept with term cuts (\p alpha_t, \p beta_t, \p v_t):
 * - alpha_j is the max of the alpha^t_j or, on a mirror column, their min, and alpha_j = alpha^t_j when all are equal;
 * - for each kept term, the combined certificate has the full length, gives alpha, and implies a right-hand side at least beta;
 * - beta is the min over the kept terms of beta^t plus the bound terms, recomputed here from each term's tightest bounds
 *   (the column bounds and every bound change of the disjunction);
 * - P5: the combined cut is valid on every kept term.
 * Returns the number of columns where the min was chosen.
 */
int checkCombinedCut(const std::vector<double>& alpha, const double beta, const std::vector<TermCutCertificate>& v_comb,
    const std::vector<std::vector<double> >& alpha_t, const std::vector<double>& beta_t, const std::vector<TermCutCertificate>& v_t,
    const std::vector<int>& kept, const Disjunction* const disj, const OsiSolverInterface* const solver, const std::string& label) {
  const int num_rows = solver->getNumRows();
  const int num_cols = solver->getNumCols();
  REQUIRE((int) alpha.size() == num_cols);
  REQUIRE((int) v_comb.size() == disj->num_terms);
  auto termAlpha = [&](const int t) { return v_t[t].empty() ? std::vector<double>(num_cols, 0.) : alpha_t[t]; };

  int num_min = 0;
  for (int col = 0; col < num_cols; col++) {
    double mx = std::numeric_limits<double>::lowest(), mn = std::numeric_limits<double>::max();
    for (const int t : kept) {
      mx = std::max(mx, termAlpha(t)[col]);
      mn = std::min(mn, termAlpha(t)[col]);
    }
    INFO(label << ": column " << col << ": alpha " << alpha[col] << ", max " << mx << ", min " << mn);
    CHECK((alpha[col] == mx || alpha[col] == mn));
    if (mx != mn && alpha[col] == mn) {
      num_min++;
    }
  }

  // beta, recomputed from each term's tightest bounds
  {
    double expected_beta = std::numeric_limits<double>::max();
    for (const int t : kept) {
      std::vector<double> lb(solver->getColLower(), solver->getColLower() + num_cols);
      std::vector<double> ub(solver->getColUpper(), solver->getColUpper() + num_cols);
      auto tighten = [&](const std::vector<int>& var, const std::vector<int>& bound, const std::vector<double>& value) {
        for (int i = 0; i < (int) var.size(); i++) {
          if (bound[i] <= 0) lb[var[i]] = std::max(lb[var[i]], value[i]);
          else ub[var[i]] = std::min(ub[var[i]], value[i]);
        }
      };
      tighten(disj->common_changed_var, disj->common_changed_bound, disj->common_changed_value);
      tighten(disj->terms[t].changed_var, disj->terms[t].changed_bound, disj->terms[t].changed_value);
      const std::vector<double> at = termAlpha(t);
      double term_rhs = v_t[t].empty() ? 0. : beta_t[t];
      for (int col = 0; col < num_cols; col++) {
        const double d = alpha[col] - at[col];
        if (d > 0.) term_rhs += d * lb[col];
        if (d < 0.) term_rhs += d * ub[col];
      }
      expected_beta = std::min(expected_beta, term_rhs);
    }
    INFO(label << ": beta " << beta << ", recomputed " << expected_beta);
    CHECK(beta == Approx(expected_beta).epsilon(1e-12).margin(1e-12));
  }

  const double tol = coeffTolerance(alpha);
  for (const int t : kept) {
    const TermCutCertificate& v = v_comb[t];
    REQUIRE((int) v.size() == getBoundMultiplierIndex(disj, t, num_rows, num_cols));
    std::vector<double> alpha_cert;
    getCutFromCertificate(alpha_cert, v, t, disj, solver);
    INFO(label << ": term " << t << ": max |certificate coefficients - alpha| = " << maxDiff(alpha_cert, alpha));
    CHECK(maxDiff(alpha_cert, alpha) <= tol);
    const double rhs = getRhsFromCertificate(v, t, disj, solver);
    INFO(label << ": term " << t << ": certificate rhs " << rhs << ", beta " << beta);
    CHECK(rhs >= beta - 1e-6 * std::max(1., std::abs(beta)));
  }
  for (int t = 0; t < disj->num_terms; t++) {
    if (std::find(kept.begin(), kept.end(), t) == kept.end()) {
      CHECK(v_comb[t].empty());
    }
  }

  // P5 on the kept terms (the combined cut is not claimed for the others)
  std::unique_ptr<Disjunction> kept_disj(disj->clone());
  kept_disj->terms.clear();
  for (const int t : kept) {
    kept_disj->terms.push_back(disj->terms[t]);
  }
  kept_disj->num_terms = kept.size();
  OsiCuts combined;
  combined.insert(makeCut(alpha, beta));
  requireValidOnTerms(solver, kept_disj.get(), combined, label + ": combined cut");
  return num_min;
} /* checkCombinedCut */

/// Certificate and status of the cut \p alpha x >= \p beta for term \p t of \p disj
CertificateStatus certificateOf(TermCutCertificate& v, const std::vector<double>& alpha, const double beta,
    const Disjunction* const disj, const int t, const OsiSolverInterface* const solver) {
  const OsiRowCut cut = makeCut(alpha, beta);
  const CoinPackedVector& row = cut.row();
  return getCertificateForTerm(v, row.getNumElements(), row.getIndices(), row.getElements(), solver, disj, t, 1e-3, NULL, beta);
} /* certificateOf */

/// The feasible terms of \p disj
std::vector<int> feasibleTerms(const Disjunction* const disj) {
  std::vector<int> kept;
  for (int t = 0; t < disj->num_terms; t++) {
    if (disj->terms[t].is_feasible) {
      kept.push_back(t);
    }
  }
  return kept;
} /* feasibleTerms */

/**
 * On VPCs of \p instance with \p num_terms terms:
 * 1. #applyCertificate on each stored certificate gives the cut's coefficients and a right-hand side at least the cut's,
 *    and P5 passes on that term cut on its own term;
 * 2. #combineTermCuts of those term cuts gives back the cut (coefficients within tolerance, right-hand side at least the cut's), and P5 passes on it;
 * 3. #combineTermCuts of perturbed term cuts (alpha^t = alpha + a pseudo-random change on a few columns, beta^t the term's LP minimum,
 *    with a new certificate) passes #checkCombinedCut; on an instance with every lower bound at least 0, beta is at least that of the rule
 *    max of the alpha^t, min of the beta^t (spkelle2/pdc), which gives the same alpha there.
 */
void checkApplyAndCombine(const std::string& instance, const std::string& label, const int num_terms) {
  GeneratedCuts gen;
  generateCuts(gen, instance, num_terms, false);
  const OsiSolverInterface* const solver = gen.solver.get();
  const Disjunction* const disj = gen.disj.get();
  const int num_cols = solver->getNumCols();
  const int num_terms_disj = disj->num_terms;
  const std::vector<int> kept = feasibleTerms(disj);
  REQUIRE(kept.size() >= 2);

  bool nonnegative = true;
  for (int col = 0; col < num_cols; col++) {
    nonnegative = nonnegative && (solver->getColLower()[col] >= 0.);
  }

  std::vector<CutCertificate> v;
  std::vector<std::vector<CertificateStatus> > status;
  getCertificatesForCuts(v, status, gen.cuts, disj, solver);

  std::mt19937 rng(11);
  std::uniform_int_distribution<int> col_dist(0, num_cols - 1);
  std::uniform_int_distribution<int> delta_dist(-2, 2);
  int num_combined = 0, num_perturbed = 0, num_stronger_than_pdc = 0;
  for (int c = 0; c < gen.cuts.sizeRowCuts(); c++) {
    const OsiRowCut& cut = gen.cuts.rowCut(c);
    const std::vector<double> coeff = denseCoeff(cut, num_cols);
    const double tol = coeffTolerance(coeff);

    // 1. Each term's cut from its stored certificate
    std::vector<std::vector<double> > alpha_t(num_terms_disj);
    std::vector<double> beta_t(num_terms_disj, std::numeric_limits<double>::lowest());
    for (const int t : kept) {
      INFO(label << ": cut " << c << ", term " << t << ": " << certificateStatusName(status[c][t]));
      REQUIRE(status[c][t] == CertificateStatus::SUCCESS);
      REQUIRE(applyCertificate(alpha_t[t], beta_t[t], v[c][t], t, disj, solver));
      CHECK(maxDiff(alpha_t[t], coeff) <= tol);
      CHECK(beta_t[t] >= cut.lb() - 1e-6 * std::max(1., std::abs(cut.lb())));
      OsiCuts term_cut;
      term_cut.insert(makeCut(alpha_t[t], beta_t[t]));
      std::unique_ptr<Disjunction> one(singleTermDisjunction(disj, t));
      requireValidOnTerms(solver, one.get(), term_cut, label + ": term cut " + std::to_string(c) + "/" + std::to_string(t));
    }
    // An empty or wrong-length certificate gives no cut
    {
      std::vector<double> a;
      double b;
      CHECK_FALSE(applyCertificate(a, b, TermCutCertificate(), kept[0], disj, solver));
      CHECK(a.empty());
      CHECK(b == std::numeric_limits<double>::lowest());
      CHECK_FALSE(applyCertificate(a, b, TermCutCertificate(3, 0.), kept[0], disj, solver));
    }

    // 2. Combined back into the cut
    std::vector<double> alpha;
    double beta;
    std::vector<TermCutCertificate> v_comb;
    REQUIRE(combineTermCuts(alpha, beta, v_comb, alpha_t, beta_t, v[c], kept, disj, solver));
    CHECK(maxDiff(alpha, coeff) <= tol);
    CHECK(beta >= cut.lb() - 1e-6 * std::max(1., std::abs(cut.lb())));
    checkCombinedCut(alpha, beta, v_comb, alpha_t, beta_t, v[c], kept, disj, solver, label + ": cut " + std::to_string(c));
    num_combined++;

    // 3. Perturbed term cuts, with new certificates
    std::vector<TermCutCertificate> v_pert(num_terms_disj);
    std::vector<std::vector<double> > alpha_pert(num_terms_disj);
    std::vector<double> beta_pert(num_terms_disj, std::numeric_limits<double>::lowest());
    bool all_ok = true;
    for (const int t : kept) {
      alpha_pert[t] = coeff;
      for (int k = 0; k < 3; k++) {
        alpha_pert[t][col_dist(rng)] += delta_dist(rng) * tol * 1e4;
      }
      // beta^t = min { alpha^t x : x in term t }, from the term LP
      OsiSolverInterface* termSolverPtr = nullptr;
      REQUIRE(getTermSolverForCertificate(termSolverPtr, disj, t, solver) == CertificateStatus::SUCCESS);
      std::unique_ptr<OsiSolverInterface> termSolver(termSolverPtr);
      termSolver->setObjective(alpha_pert[t].data());
      termSolver->resolve();
      if (!termSolver->isProvenOptimal()) { all_ok = false; break; }
      const double lp_min = termSolver->getObjValue();
      const double b = lp_min - 1e-7 * std::max(1., std::abs(lp_min));
      if (certificateOf(v_pert[t], alpha_pert[t], b, disj, t, solver) != CertificateStatus::SUCCESS) { all_ok = false; break; }
      REQUIRE(applyCertificate(alpha_pert[t], beta_pert[t], v_pert[t], t, disj, solver));
    }
    if (!all_ok) {
      continue;
    }
    int num_mirror = -1;
    REQUIRE(combineTermCuts(alpha, beta, v_comb, alpha_pert, beta_pert, v_pert, kept, disj, solver, &num_mirror));
    const int num_min = checkCombinedCut(alpha, beta, v_comb, alpha_pert, beta_pert, v_pert, kept, disj, solver,
        label + ": perturbed cut " + std::to_string(c));
    CHECK(num_min == num_mirror);
    num_perturbed++;
    if (nonnegative) {
      CHECK(num_mirror == 0);
      double pdc_beta = std::numeric_limits<double>::max();
      for (const int t : kept) {
        pdc_beta = std::min(pdc_beta, beta_pert[t]);
      }
      CHECK(beta >= pdc_beta - 1e-9 * std::max(1., std::abs(pdc_beta)));
      num_stronger_than_pdc += (beta > pdc_beta + 1e-9 * std::max(1., std::abs(pdc_beta)));
    }
  } // loop over cuts
  WARN(label << ": " << num_combined << " cuts combined back, " << num_perturbed << " with perturbed term cuts"
      << (nonnegative ? ", " + std::to_string(num_stronger_than_pdc) + " with a larger rhs than the max/min rule" : std::string()));
  CHECK(num_combined == gen.cuts.sizeRowCuts());
  CHECK(num_perturbed > 0);
  if (nonnegative) {
    // The perturbations are seeded; some term with a positive lower bound where alpha_j > alpha^t_j gives a larger rhs
    CHECK(num_stronger_than_pdc > 0);
  }
} /* checkApplyAndCombine */

} // namespace

TEST_CASE("applyCertificate and combineTermCuts on VPCs: bm23 -d 8", "[certificate_reuse]") {
  checkApplyAndCombine("bm23.mps.gz", "bm23", 8);
}

TEST_CASE("applyCertificate and combineTermCuts on VPCs: p0033 -d 8", "[certificate_reuse]") {
  checkApplyAndCombine("p0033.mps.gz", "p0033", 8);
}

TEST_CASE("applyCertificate and combineTermCuts on VPCs with ranged rows: bm23_negL -d 8", "[certificate_reuse]") {
  checkApplyAndCombine("test/bm23_negL.mps.gz", "bm23_negL", 8);
}

TEST_CASE("Certificates for a term flagged infeasible, a warm start, and the bases of the certificates", "[certificate_reuse]") {
  GeneratedCuts gen;
  generateCuts(gen, "bm23.mps.gz", 8, true); // full tree: every feasible term has basis_extended
  const OsiSolverInterface* const solver = gen.solver.get();
  const Disjunction* const disj = gen.disj.get();
  REQUIRE(disj->common_ineqs.empty());
  const std::vector<int> kept = feasibleTerms(disj);
  REQUIRE(!kept.empty());

  SECTION("a feasible term flagged infeasible is solved with ignore_feasible_flag") {
    const int t = kept[0];
    std::unique_ptr<Disjunction> stale(disj->clone());
    stale->terms[t].is_feasible = false;
    OsiSolverInterface* termSolverPtr = nullptr;
    CHECK(getTermSolverForCertificate(termSolverPtr, stale.get(), t, solver) == CertificateStatus::TERM_INFEASIBLE);
    CHECK(termSolverPtr == nullptr);
    REQUIRE(getTermSolverForCertificate(termSolverPtr, stale.get(), t, solver, 1e-3, NULL, nullptr, true) == CertificateStatus::SUCCESS);
    std::unique_ptr<OsiSolverInterface> termSolver(termSolverPtr);
    OsiCuts checked;
    for (int c = 0; c < gen.cuts.sizeRowCuts(); c++) {
      const OsiRowCut& cut = gen.cuts.rowCut(c);
      TermCutCertificate v;
      const CoinPackedVector& row = cut.row();
      INFO("cut " << c);
      REQUIRE(getCertificate(v, row.getNumElements(), row.getIndices(), row.getElements(), termSolver.get(), NULL, cut.lb())
          == CertificateStatus::SUCCESS);
      std::vector<double> alpha_t;
      double beta_t;
      REQUIRE(applyCertificate(alpha_t, beta_t, v, t, stale.get(), solver));
      checked.insert(makeCut(alpha_t, beta_t));
    }
    // P5 decides feasibility itself (it does not read is_feasible)
    std::unique_ptr<Disjunction> one(singleTermDisjunction(stale.get(), t));
    requireValidOnTerms(solver, one.get(), checked, "term flagged infeasible");
  }

  SECTION("an infeasible term is still TERM_INFEASIBLE with ignore_feasible_flag") {
    // A term with an empty LP: the first feasible term with x_0 >= (upper bound of x_0) + 1 added
    std::unique_ptr<Disjunction> with_empty(disj->clone());
    DisjunctiveTerm term = disj->terms[kept[0]];
    term.changed_var.push_back(0);
    term.changed_bound.push_back(0);
    term.changed_value.push_back(solver->getColUpper()[0] + 1.);
    term.is_feasible = true; // a stale flag
    with_empty->terms.push_back(term);
    with_empty->num_terms++;
    const int t_inf = with_empty->num_terms - 1;
    OsiSolverInterface* termSolverPtr = nullptr;
    CHECK(getTermSolverForCertificate(termSolverPtr, with_empty.get(), t_inf, solver, 1e-3, NULL, nullptr, true) == CertificateStatus::TERM_INFEASIBLE);
    CHECK(termSolverPtr == nullptr);
    with_empty->terms[t_inf].is_feasible = false;
    CHECK(getTermSolverForCertificate(termSolverPtr, with_empty.get(), t_inf, solver, 1e-3, NULL, nullptr, true) == CertificateStatus::TERM_INFEASIBLE);
    CHECK(termSolverPtr == nullptr);
  }

  SECTION("solving from basis_extended ends at basis_extended") {
    int num_warm = 0;
    for (const int t : kept) {
      const CoinWarmStartBasis* const ws = dynamic_cast<const CoinWarmStartBasis*>(disj->terms[t].basis_extended);
      if (!ws) continue;
      INFO("term " << t);
      // From basis_extended (optimal for the term LP), the LP ends at that basis.
      // A consistency check only: here the solve also reaches it without the warm start, which the constructed case
      // "getTermSolverForCertificate uses the warm start it is given" tests instead
      OsiSolverInterface* termSolverPtr = nullptr;
      REQUIRE(getTermSolverForCertificate(termSolverPtr, disj, t, solver, 1e-3, NULL, ws) == CertificateStatus::SUCCESS);
      std::unique_ptr<OsiSolverInterface> termSolver(termSolverPtr);
      std::unique_ptr<CoinWarmStart> end_ws(termSolver->getWarmStart());
      const CoinWarmStartBasis* const end_basis = dynamic_cast<const CoinWarmStartBasis*>(end_ws.get());
      REQUIRE(end_basis != nullptr);
      REQUIRE(end_basis->getNumStructural() == ws->getNumStructural());
      REQUIRE(end_basis->getNumArtificial() == ws->getNumArtificial());
      for (int col = 0; col < ws->getNumStructural(); col++) {
        CHECK(end_basis->getStructStatus(col) == ws->getStructStatus(col));
      }
      for (int row = 0; row < ws->getNumArtificial(); row++) {
        CHECK(end_basis->getArtifStatus(row) == ws->getArtifStatus(row));
      }
      num_warm++;
    }
    CHECK(num_warm > 0);
  }

  SECTION("the basis behind each certificate") {
    std::vector<CutCertificate> v;
    std::vector<std::vector<CertificateStatus> > status;
    std::vector<std::vector<std::shared_ptr<CoinWarmStartBasis> > > bases;
    getCertificatesForCuts(v, status, gen.cuts, disj, solver, 1e-3, NULL, &bases);
    REQUIRE((int) bases.size() == gen.cuts.sizeRowCuts());
    int num_bases = 0;
    for (int c = 0; c < gen.cuts.sizeRowCuts(); c++) {
      REQUIRE((int) bases[c].size() == disj->num_terms);
      for (int t = 0; t < disj->num_terms; t++) {
        INFO("cut " << c << ", term " << t << ": " << certificateStatusName(status[c][t]));
        if (status[c][t] != CertificateStatus::SUCCESS) {
          CHECK(bases[c][t] == nullptr);
          continue;
        }
        REQUIRE(bases[c][t] != nullptr);
        CHECK(bases[c][t]->getNumStructural() == solver->getNumCols());
        CHECK(bases[c][t]->getNumArtificial() == solver->getNumRows() + getNumDisjunctiveRows(disj, t));
        // That basis is optimal for minimizing the cut on the term: warm-started from it, the LP needs no iteration
        OsiSolverInterface* termSolverPtr = nullptr;
        REQUIRE(getTermSolverForCertificate(termSolverPtr, disj, t, solver) == CertificateStatus::SUCCESS);
        std::unique_ptr<OsiSolverInterface> termSolver(termSolverPtr);
        const std::vector<double> coeff = denseCoeff(gen.cuts.rowCut(c), solver->getNumCols());
        termSolver->setObjective(coeff.data());
        REQUIRE(termSolver->setWarmStart(bases[c][t].get()));
        termSolver->resolve();
        CHECK(termSolver->isProvenOptimal());
        CHECK(termSolver->getIterationCount() == 0);
        num_bases++;
      }
    }
    CHECK(num_bases > 0);
  }
}

namespace {
/// A small LP: \p num_cols columns with bounds [\p lb, \p ub], one row sum x >= -100, objective 0 (only the term LPs matter here)
std::unique_ptr<OsiSolverInterface> smallLP(const std::vector<double>& lb, const std::vector<double>& ub) {
  const int num_cols = lb.size();
  std::unique_ptr<OsiClpSolverInterface> solver(new OsiClpSolverInterface);
  solver->messageHandler()->setLogLevel(0);
  CoinPackedMatrix mat(false, 0, 0);
  mat.setDimensions(0, num_cols);
  CoinPackedVector row;
  for (int col = 0; col < num_cols; col++) row.insert(col, 1.);
  mat.appendRow(row);
  std::vector<double> obj(num_cols, 0.), rlb(1, -100.), rub(1, solver->getInfinity());
  std::vector<double> clb = lb, cub = ub;
  for (double& b : clb) if (b == -std::numeric_limits<double>::infinity()) b = -solver->getInfinity();
  for (double& b : cub) if (b == std::numeric_limits<double>::infinity()) b = solver->getInfinity();
  solver->loadProblem(mat, clb.data(), cub.data(), obj.data(), rlb.data(), rub.data());
  for (int col = 0; col < num_cols; col++) solver->setInteger(col);
  solver->initialSolve();
  REQUIRE(solver->isProvenOptimal());
  return std::unique_ptr<OsiSolverInterface>(solver.release());
} /* smallLP */

/// Two terms on column 0: x_0 <= \p split and x_0 >= \p split + 1
TermListDisjunction splitDisjunction(const double split) {
  TermListDisjunction disj;
  disj.setupAsNew();
  for (int t = 0; t < 2; t++) {
    DisjunctiveTerm term;
    term.changed_var.push_back(0);
    term.changed_bound.push_back(t == 0 ? 1 : 0);
    term.changed_value.push_back(t == 0 ? split : split + 1.);
    term.obj = std::numeric_limits<double>::max();
    term.is_feasible = true;
    disj.terms.push_back(term);
  }
  disj.num_terms = 2;
  return disj;
} /* splitDisjunction */

/// Term cuts alpha^t x >= beta^t with certificates (from the term LPs); requires every certificate
void termCutsWithCertificates(std::vector<std::vector<double> >& alpha_t, std::vector<double>& beta_t, std::vector<TermCutCertificate>& v_t,
    const std::vector<std::vector<double> >& alpha_in, const std::vector<double>& beta_in,
    const Disjunction* const disj, const OsiSolverInterface* const solver) {
  const int num_terms = alpha_in.size();
  alpha_t.assign(num_terms, std::vector<double>());
  beta_t.assign(num_terms, std::numeric_limits<double>::lowest());
  v_t.assign(num_terms, TermCutCertificate());
  for (int t = 0; t < num_terms; t++) {
    INFO("term " << t);
    REQUIRE(certificateOf(v_t[t], alpha_in[t], beta_in[t], disj, t, solver) == CertificateStatus::SUCCESS);
    REQUIRE(applyCertificate(alpha_t[t], beta_t[t], v_t[t], t, disj, solver));
  }
} /* termCutsWithCertificates */
} // namespace

TEST_CASE("combineTermCuts on constructed instances: negative, positive and infinite lower bounds", "[certificate_reuse]") {
  const double inf = std::numeric_limits<double>::infinity();
  std::vector<double> alpha, beta_t;
  double beta;
  std::vector<TermCutCertificate> v_comb, v_t;
  std::vector<std::vector<double> > alpha_t;
  const std::vector<int> kept = {0, 1};

  SECTION("negative lower bound: the max/min rule cuts off a feasible point, the bound-aware rule does not") {
    // x_0 in [-5, 5], x_1 in [0, 5]; terms x_0 <= -1 and x_0 >= 0; term cuts -x_0 >= 1 and x_0 >= 0
    std::unique_ptr<OsiSolverInterface> solver = smallLP({-5., 0.}, {5., 5.});
    TermListDisjunction disj = splitDisjunction(-1.);
    termCutsWithCertificates(alpha_t, beta_t, v_t, {{-1., 0.}, {1., 0.}}, {1., 0.}, &disj, solver.get());

    // The max/min rule (spkelle2/pdc): x_0 >= 0, which removes x_0 = -1 of the first term
    OsiCuts pdc_cut;
    pdc_cut.insert(makeCut({1., 0.}, 0.));
    CutValidityOptions options;
    options.check_disj_integer_sol = false;
    const CutValidityResult pdc_result = checkCutsOnDisjunction(solver.get(), &disj, pdc_cut, options);
    CHECK_FALSE(pdc_result.violations.empty());

    REQUIRE(combineTermCuts(alpha, beta, v_comb, alpha_t, beta_t, v_t, kept, &disj, solver.get()));
    CHECK(alpha[0] == 1.);
    CHECK(beta == Approx(-9.)); // first term: 1 + (1 - (-1)) * (-5)
    checkCombinedCut(alpha, beta, v_comb, alpha_t, beta_t, v_t, kept, &disj, solver.get(), "negative lower bound");
  }

  SECTION("positive lower bound: the term's own branching bound gives a larger rhs than the max/min rule") {
    // x_0 in [1, 5], x_1 in [0, 5]; terms x_0 <= 1 and x_0 >= 2; term cuts x_0 + x_1 >= 1 and x_1 >= 0
    std::unique_ptr<OsiSolverInterface> solver = smallLP({1., 0.}, {5., 5.});
    TermListDisjunction disj = splitDisjunction(1.);
    termCutsWithCertificates(alpha_t, beta_t, v_t, {{1., 1.}, {0., 1.}}, {1., 0.}, &disj, solver.get());
    REQUIRE(combineTermCuts(alpha, beta, v_comb, alpha_t, beta_t, v_t, kept, &disj, solver.get()));
    CHECK(alpha == std::vector<double>({1., 1.}));
    CHECK(beta == Approx(1.)); // max/min rule: min(1, 0) = 0; second term: 0 + (1 - 0) * 2 = 2
    checkCombinedCut(alpha, beta, v_comb, alpha_t, beta_t, v_t, kept, &disj, solver.get(), "positive lower bound");
  }

  SECTION("infinite lower bound: the mirror min with the terms' upper bounds") {
    // x_0 in (-inf, 5]; terms x_0 <= 0 and x_0 >= 1; term cuts -x_0 >= 0 and x_0 >= 1
    std::unique_ptr<OsiSolverInterface> solver = smallLP({-inf, 0.}, {5., 5.});
    TermListDisjunction disj = splitDisjunction(0.);
    termCutsWithCertificates(alpha_t, beta_t, v_t, {{-1., 0.}, {1., 0.}}, {0., 1.}, &disj, solver.get());
    int num_mirror = 0;
    REQUIRE(combineTermCuts(alpha, beta, v_comb, alpha_t, beta_t, v_t, kept, &disj, solver.get(), &num_mirror));
    CHECK(num_mirror == 1);
    CHECK(alpha[0] == -1.);
    CHECK(beta == Approx(-9.)); // second term: 1 + (-1 - 1) * 5
    CHECK(checkCombinedCut(alpha, beta, v_comb, alpha_t, beta_t, v_t, kept, &disj, solver.get(), "infinite lower bound") == 1);
  }

  SECTION("infinite lower and upper bounds: no combined cut") {
    std::unique_ptr<OsiSolverInterface> solver = smallLP({-inf, 0.}, {inf, 5.});
    TermListDisjunction disj = splitDisjunction(0.);
    termCutsWithCertificates(alpha_t, beta_t, v_t, {{-1., 0.}, {1., 0.}}, {0., 1.}, &disj, solver.get());
    CHECK_FALSE(combineTermCuts(alpha, beta, v_comb, alpha_t, beta_t, v_t, kept, &disj, solver.get()));
    CHECK(alpha.empty());
    CHECK(beta == std::numeric_limits<double>::lowest());
  }

  SECTION("a feasible term with no certificate is the zero placeholder") {
    // x_0 in [-5, 5]; first term's cut -x_0 >= 1, second term with no certificate (0 x >= 0)
    std::unique_ptr<OsiSolverInterface> solver = smallLP({-5., 0.}, {5., 5.});
    TermListDisjunction disj = splitDisjunction(-1.);
    termCutsWithCertificates(alpha_t, beta_t, v_t, {{-1., 0.}, {1., 0.}}, {1., 0.}, &disj, solver.get());
    v_t[1].clear();
    REQUIRE(combineTermCuts(alpha, beta, v_comb, alpha_t, beta_t, v_t, kept, &disj, solver.get()));
    CHECK(alpha[0] == 0.); // max(-1, 0)
    CHECK(beta == Approx(-4.)); // first term: 1 + (0 - (-1)) * (-5); second term: 0
    checkCombinedCut(alpha, beta, v_comb, alpha_t, beta_t, v_t, kept, &disj, solver.get(), "zero placeholder");
  }

  SECTION("the mirror with the upper bound from the term's own bound change") {
    // x_0 in (-inf, 10]; terms x_0 <= 0 and 1 <= x_0 <= 3; term cuts -x_0 >= 0 and x_0 >= 1
    std::unique_ptr<OsiSolverInterface> solver = smallLP({-inf, 0.}, {10., 5.});
    TermListDisjunction disj = splitDisjunction(0.);
    disj.terms[1].changed_var.push_back(0);
    disj.terms[1].changed_bound.push_back(1);
    disj.terms[1].changed_value.push_back(3.);
    termCutsWithCertificates(alpha_t, beta_t, v_t, {{-1., 0.}, {1., 0.}}, {0., 1.}, &disj, solver.get());
    int num_mirror = 0;
    REQUIRE(combineTermCuts(alpha, beta, v_comb, alpha_t, beta_t, v_t, kept, &disj, solver.get(), &num_mirror));
    CHECK(num_mirror == 1);
    CHECK(alpha[0] == -1.);
    CHECK(beta == Approx(-5.)); // second term: 1 + (-1 - 1) * 3 (the column bound 10 would give -19)
    checkCombinedCut(alpha, beta, v_comb, alpha_t, beta_t, v_t, kept, &disj, solver.get(), "upper bound from a bound change");
  }

  SECTION("a term's own lower bound sets beta, with a common bound change and a common inequality before the term's rows") {
    // x_0, x_1 in [0, 5]; common: x_1 <= 5 (bound change) and x_0 + x_1 >= -50 (inequality);
    // terms x_0 <= 1, x_1 >= 2 and x_0 >= 2; term cuts x_0 + x_1 >= 2 and x_1 >= 0
    std::unique_ptr<OsiSolverInterface> solver = smallLP({0., 0.}, {5., 5.});
    TermListDisjunction disj = splitDisjunction(1.);
    disj.common_changed_var.push_back(1);
    disj.common_changed_bound.push_back(1);
    disj.common_changed_value.push_back(5.);
    OsiRowCut common;
    common.setRow(CoinPackedVector(2, std::vector<int>({0, 1}).data(), std::vector<double>({1., 1.}).data()));
    common.setLb(-50.);
    common.setUb(solver->getInfinity());
    disj.common_ineqs.push_back(common);
    disj.terms[0].changed_var.push_back(1);
    disj.terms[0].changed_bound.push_back(0);
    disj.terms[0].changed_value.push_back(2.);
    termCutsWithCertificates(alpha_t, beta_t, v_t, {{1., 1.}, {0., 1.}}, {2., 0.}, &disj, solver.get());
    REQUIRE(combineTermCuts(alpha, beta, v_comb, alpha_t, beta_t, v_t, kept, &disj, solver.get()));
    CHECK(alpha == std::vector<double>({1., 1.}));
    CHECK(beta == Approx(2.)); // second term: 0 + (1 - 0) * 2; the column bound 0 would give 0, as would the max/min rule
    checkCombinedCut(alpha, beta, v_comb, alpha_t, beta_t, v_t, kept, &disj, solver.get(), "term lower bound, common rows");
  }

  SECTION("getTermSolverForCertificate uses the warm start it is given") {
    // Objective 0, so every feasible basis of a term LP is optimal and the solve keeps the one it starts from.
    // x_0 in [-5, 5], x_1 in [0, 5]; term 0 is x_0 <= -1 (row -x_0 >= 1). Start with x_1 at its upper bound, rows basic.
    std::unique_ptr<OsiSolverInterface> solver = smallLP({-5., 0.}, {5., 5.});
    TermListDisjunction disj = splitDisjunction(-1.);
    const int num_rows = solver->getNumRows() + getNumDisjunctiveRows(&disj, 0);
    CoinWarmStartBasis ws;
    ws.setSize(2, num_rows);
    ws.setStructStatus(0, CoinWarmStartBasis::atLowerBound);
    ws.setStructStatus(1, CoinWarmStartBasis::atUpperBound);
    for (int row = 0; row < num_rows; row++) ws.setArtifStatus(row, CoinWarmStartBasis::basic);
    OsiSolverInterface* termSolverPtr = nullptr;
    REQUIRE(getTermSolverForCertificate(termSolverPtr, &disj, 0, solver.get(), 1e-3, NULL, &ws) == CertificateStatus::SUCCESS);
    std::unique_ptr<OsiSolverInterface> termSolver(termSolverPtr);
    CHECK(termSolver->getColSolution()[1] == Approx(5.));
    // Without it, the LP stays at the basis of the solver it was copied from (x_1 at its lower bound 0)
    REQUIRE(solver->getColSolution()[1] == Approx(0.));
    REQUIRE(getTermSolverForCertificate(termSolverPtr, &disj, 0, solver.get()) == CertificateStatus::SUCCESS);
    termSolver.reset(termSolverPtr);
    CHECK(termSolver->getColSolution()[1] == Approx(0.));
  }

  SECTION("no kept terms, or a kept term whose certificate has the wrong length") {
    std::unique_ptr<OsiSolverInterface> solver = smallLP({-5., 0.}, {5., 5.});
    TermListDisjunction disj = splitDisjunction(-1.);
    termCutsWithCertificates(alpha_t, beta_t, v_t, {{-1., 0.}, {1., 0.}}, {1., 0.}, &disj, solver.get());
    CHECK_FALSE(combineTermCuts(alpha, beta, v_comb, alpha_t, beta_t, v_t, std::vector<int>(), &disj, solver.get()));
    v_t[0].pop_back();
    CHECK_FALSE(combineTermCuts(alpha, beta, v_comb, alpha_t, beta_t, v_t, kept, &disj, solver.get()));
  }
}

#ifdef USE_EIGEN
TEST_CASE("Eigen certificates equal the dual certificates: bm23 and p0033 -d 8", "[certificate_reuse][eigen]") {
  for (const std::string instance : {"bm23.mps.gz", "p0033.mps.gz"}) {
    GeneratedCuts gen;
    generateCuts(gen, instance, 8, false);
    const OsiSolverInterface* const solver = gen.solver.get();
    const Disjunction* const disj = gen.disj.get();
    int num_compared = 0;
    for (const int t : feasibleTerms(disj)) {
      OsiSolverInterface* termSolverPtr = nullptr;
      REQUIRE(getTermSolverForCertificate(termSolverPtr, disj, t, solver) == CertificateStatus::SUCCESS);
      std::unique_ptr<OsiSolverInterface> termSolver(termSolverPtr);
      const int num_rows = termSolver->getNumRows(), num_cols = termSolver->getNumCols();
      for (int c = 0; c < gen.cuts.sizeRowCuts(); c++) {
        const OsiRowCut& cut = gen.cuts.rowCut(c);
        const CoinPackedVector& row = cut.row();
        TermCutCertificate v_eigen;
        INFO(instance << ": cut " << c << ", term " << t);
        // With USE_EIGEN, getCertificate solves the linear system on the optimal basis; the LP stays solved at that basis
        REQUIRE(getCertificate(v_eigen, row.getNumElements(), row.getIndices(), row.getElements(), termSolver.get(), NULL, cut.lb())
            == CertificateStatus::SUCCESS);
        TermCutCertificate v_dual(num_rows + num_cols, 0.);
        for (int r = 0; r < num_rows; r++) v_dual[r] = termSolver->getRowPrice()[r];
        for (int col = 0; col < num_cols; col++) v_dual[num_rows + col] = termSolver->getReducedCost()[col];
        double max_abs = 1.;
        for (const double y : v_dual) max_abs = std::max(max_abs, std::abs(y));
        INFO("max |eigen - dual| = " << maxDiff(v_eigen, v_dual) << ", largest |dual| " << max_abs);
        CHECK(maxDiff(v_eigen, v_dual) <= 1e-6 * max_abs);
        num_compared++;
      }
    }
    WARN(instance << ": " << num_compared << " (cut, term) pairs compared");
    CHECK(num_compared > 0);
  }
}
#endif // USE_EIGEN
