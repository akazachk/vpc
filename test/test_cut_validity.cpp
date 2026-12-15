/**
 * @file test_cut_validity.cpp
 * @brief Check that cuts saved with --save_cuts are valid for the integer hull of an instance
 *
 * Usage: test_cut_validity instance.mps[.gz] cuts.txt.gz points.txt.gz|- [mip_time]
 *
 * Two checks, each optional:
 *  - Known points: if a points file is given (not "-"), no cut may remove any of its points.
 *    The file holds lines "NUM_COLS n", "NUM_POINTS k",
 *    and one line per point "POINT nnz j_1 v_1 ... j_nnz v_nnz" (0-based column indices); lines starting with '#' are comments.
 *    Each point is first checked to be feasible for the instance (bounds, rows, integrality, to 1e-9).
 *  - MIP minimum: if mip_time > 0, for each cut a x >= b, Cbc minimizes a x over the instance (time limit mip_time seconds per cut).
 *    The cut is invalid if an integer-feasible solution with a x < b - tol is found.
 *    If Cbc stops on the time limit with neither such a solution nor a bound >= b - tol, the cut is reported as inconclusive (not a failure).
 * A cut a x >= b is violated by a point if b - a x > tol = 1e-6 * max(1, |b|, max_j |a_j|).
 *
 * Needs Cbc (only for the MIP check), Clp, Osi, CoinUtils, and zlib.
 * Build and run with `make unit_test_cut_validity`, which runs test/run_cut_validity_test.sh (see there), or build directly, e.g.:
 *   g++ -std=c++17 -DSAVE_NODE_INFO -Iinclude -isystem /path/to/coin-or test/test_cut_validity.cpp src/cut/CutIO.cpp \
 *     -lCbc -lCgl -lOsiClp -lClp -lOsi -lCoinUtils -lz -o test_cut_validity
 * Keep -DSAVE_NODE_INFO when Cbc was built with it (as setup/install_coin.sh does); without it the test sees a
 * smaller CbcModel than libCbc does, and the MIP check can crash (issue #172).
 *
 * Exit code: 0 if no cut is found to be invalid, 1 if some cut is invalid, 2 on bad input.
 */
#include <algorithm>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <limits>
#include <sstream>
#include <string>
#include <vector>

#include <zlib.h>

#include <CbcModel.hpp>
#include <CoinPackedMatrix.hpp>
#include <OsiClpSolverInterface.hpp>
#include <OsiCuts.hpp>
#include <OsiRowCut.hpp>

#include "CutIO.hpp"

namespace {
/// Read a (possibly gzipped) text file into \p contents
bool readGzFile(const std::string& filename, std::string& contents) {
  gzFile f = gzopen(filename.c_str(), "rb");
  if (!f) return false;
  char buf[1 << 16];
  int n;
  while ((n = gzread(f, buf, sizeof(buf))) > 0) contents.append(buf, n);
  gzclose(f);
  return n == 0;
}

bool readPoints(const std::string& filename, int& num_cols, std::vector<std::vector<double>>& points) {
  std::string contents;
  if (!readGzFile(filename, contents)) return false;
  std::istringstream in(contents);
  std::string line;
  int num_points = -1;
  num_cols = -1;
  while (std::getline(in, line)) {
    if (line.empty() || line[0] == '#') continue;
    std::istringstream ls(line);
    std::string key;
    ls >> key;
    if (key == "NUM_COLS") {
      ls >> num_cols;
    } else if (key == "NUM_POINTS") {
      ls >> num_points;
    } else if (key == "POINT") {
      if (num_cols <= 0) return false;
      int nnz = -1;
      ls >> nnz;
      std::vector<double> x(num_cols, 0.);
      for (int k = 0; k < nnz; k++) {
        int j = -1;
        double v = 0.;
        if (!(ls >> j >> v) || j < 0 || j >= num_cols) return false;
        x[j] = v;
      }
      points.push_back(x);
    } else {
      return false;
    }
  }
  return num_cols > 0 && num_points == static_cast<int>(points.size());
}

/// Tolerance for the violation of cut a x >= b
double cutTolerance(const OsiRowCut* const cut) {
  double max_abs_coeff = 0.;
  for (int k = 0; k < cut->row().getNumElements(); k++) {
    max_abs_coeff = std::max(max_abs_coeff, std::abs(cut->row().getElements()[k]));
  }
  return 1e-6 * std::max({1., std::abs(cut->lb()), max_abs_coeff});
}
} // namespace

int main(int argc, char** argv) {
  if (argc != 4 && argc != 5) {
    std::printf("Usage: %s instance.mps[.gz] cuts.txt.gz points.txt.gz|- [mip_time]\n", argv[0]);
    return 2;
  }
  const std::string points_file = argv[3];
  const double mip_time = (argc == 5) ? std::atof(argv[4]) : 0.;

  OsiClpSolverInterface solver;
  solver.messageHandler()->setLogLevel(0);
  if (solver.readMps(argv[1], "") != 0) {
    std::printf("ERROR: could not read instance %s\n", argv[1]);
    return 2;
  }
  const int n = solver.getNumCols();
  const int m = solver.getNumRows();

  CutFileInfo info;
  std::vector<OsiCuts> cuts_by_round;
  std::string err;
  if (!readCutsFromFile(argv[2], info, cuts_by_round, err)) {
    std::printf("ERROR: could not read cuts from %s: %s\n", argv[2], err.c_str());
    return 2;
  }
  if (info.num_cols != n) {
    std::printf("ERROR: cut file has %d columns, instance has %d\n", info.num_cols, n);
    return 2;
  }

  std::vector<std::vector<double>> points;
  if (points_file != "-") {
    int num_cols_pts = -1;
    if (!readPoints(points_file, num_cols_pts, points) || num_cols_pts != n) {
      std::printf("ERROR: could not read points from %s (or wrong number of columns)\n", points_file.c_str());
      return 2;
    }
  }

  // Every point must be integer-feasible for the instance
  const CoinPackedMatrix* mat = solver.getMatrixByRow();
  std::vector<double> activity(m);
  for (size_t p = 0; p < points.size(); p++) {
    const double* x = points[p].data();
    double max_viol = 0.;
    for (int j = 0; j < n; j++) {
      max_viol = std::max({max_viol, solver.getColLower()[j] - x[j], x[j] - solver.getColUpper()[j]});
      if (solver.isInteger(j)) max_viol = std::max(max_viol, std::abs(x[j] - std::round(x[j])));
    }
    mat->times(x, activity.data());
    for (int i = 0; i < m; i++) {
      max_viol = std::max({max_viol, solver.getRowLower()[i] - activity[i], activity[i] - solver.getRowUpper()[i]});
    }
    if (max_viol > 1e-9) {
      std::printf("ERROR: point %zu is not feasible for the instance (max violation %g)\n", p, max_viol);
      return 2;
    }
  }

  // Check each cut
  int num_cuts = 0, num_bad_cuts = 0, num_inconclusive = 0, num_removed_points = 0;
  std::vector<bool> removed(points.size(), false);
  for (size_t round = 0; round < cuts_by_round.size(); round++) {
    const OsiCuts& cuts = cuts_by_round[round];
    for (int c = 0; c < cuts.sizeRowCuts(); c++) {
      num_cuts++;
      const OsiRowCut* cut = cuts.rowCutPtr(c);
      const int nnz = cut->row().getNumElements();
      const int* ind = cut->row().getIndices();
      const double* el = cut->row().getElements();
      const double rhs = cut->lb();
      const double tol = cutTolerance(cut);
      const char* obj_type = (c < (int) info.rounds[round].obj_type.size()) ? info.rounds[round].obj_type[c].c_str() : "?";
      bool bad = false;
      std::string msg;

      // Known points
      int num_removed = 0;
      double worst = 0.;
      size_t worst_point = 0;
      for (size_t p = 0; p < points.size(); p++) {
        double act = 0.;
        for (int k = 0; k < nnz; k++) act += el[k] * points[p][ind[k]];
        const double viol = rhs - act;
        if (viol > tol) {
          num_removed++;
          removed[p] = true;
          if (viol > worst) { worst = viol; worst_point = p; }
        }
      }
      if (num_removed > 0) {
        bad = true;
        char buf[256];
        std::snprintf(buf, sizeof(buf), " removes %d of %zu known points (worst: point %zu, violation %g);",
            num_removed, points.size(), worst_point, worst);
        msg += buf;
      }

      // Minimum of the cut over the instance
      if (mip_time > 0.) {
        std::vector<double> obj(n, 0.);
        for (int k = 0; k < nnz; k++) obj[ind[k]] = el[k];
        OsiClpSolverInterface cutSolver(solver);
        cutSolver.setObjSense(1.);
        cutSolver.setObjective(obj.data());
        cutSolver.initialSolve();
        CbcModel model(cutSolver);
        model.setLogLevel(0);
        model.messageHandler()->setLogLevel(0);
        model.solver()->messageHandler()->setLogLevel(0);
        model.setMaximumSeconds(mip_time);
        model.branchAndBound();
        const bool has_sol = (model.bestSolution() != NULL);
        const double best = has_sol ? model.getObjValue() : std::numeric_limits<double>::max();
        const double bound = model.getBestPossibleObjValue();
        char buf[256];
        if (has_sol && best < rhs - tol) {
          bad = true;
          std::snprintf(buf, sizeof(buf), " MIP minimum %.10g (proven optimal %d) < rhs;", best, model.isProvenOptimal());
          msg += buf;
        } else if (bound < rhs - tol && !model.isProvenOptimal()) {
          num_inconclusive++;
          std::printf("NOTE: round %zu cut %d (%s): MIP check inconclusive (best %g, bound %g, rhs %g)\n",
              round, c, obj_type, best, bound, rhs);
        }
      }

      if (bad) {
        num_bad_cuts++;
        if (num_bad_cuts <= 5) { // print details for the first few cuts only
          std::printf("FAIL: round %zu cut %d (%s), rhs %g, tol %g:%s\n", round, c, obj_type, rhs, tol, msg.c_str());
        }
      }
    }
  }
  for (bool r : removed) num_removed_points += r;

  std::printf("%s: %d cuts, %d invalid", (num_bad_cuts == 0) ? "PASS" : "FAIL", num_cuts, num_bad_cuts);
  if (!points.empty()) std::printf(", %d of %zu known points removed", num_removed_points, points.size());
  if (mip_time > 0.) std::printf(", %d MIP checks inconclusive", num_inconclusive);
  std::printf("\n");
  return (num_bad_cuts == 0) ? 0 : 1;
}
