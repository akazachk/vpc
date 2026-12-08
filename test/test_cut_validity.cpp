/**
 * @file test_cut_validity.cpp
 * @brief Check that cuts saved with --save_cuts remove none of a set of known integer-feasible points
 *
 * Usage: test_cut_validity instance.mps[.gz] cuts.txt.gz points.txt.gz
 *
 * The points file holds lines "NUM_COLS n", "NUM_POINTS k",
 * and one line per point "POINT nnz j_1 v_1 ... j_nnz v_nnz" (0-based column indices); lines starting with '#' are comments.
 * Each point is first checked to be feasible for the instance (bounds, rows, integrality, to 1e-9).
 * A cut a x >= b removes a point if b - a x > 1e-6 * max(1, |b|, max_j |a_j|).
 *
 * Needs only OsiClp, Clp, Osi, CoinUtils, and zlib. Build and run with `make unit_test_cut_validity`
 * (which runs test/run_cut_validity_test.sh on miplib2/cracpb1, an instance with a ranged row; see issue #104),
 * or build directly, e.g.:
 *   g++ -std=c++17 -Iinclude -isystem /path/to/coin-or test/test_cut_validity.cpp src/cut/CutIO.cpp -lOsiClp -lClp -lOsi -lCoinUtils -lz -o test_cut_validity
 *
 * Exit code: 0 if every cut is satisfied by every point, 1 if some cut removes a point, 2 on bad input.
 */
#include <algorithm>
#include <cmath>
#include <cstdio>
#include <sstream>
#include <string>
#include <vector>

#include <zlib.h>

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
} // namespace

int main(int argc, char** argv) {
  if (argc != 4) {
    std::printf("Usage: %s instance.mps[.gz] cuts.txt.gz points.txt.gz\n", argv[0]);
    return 2;
  }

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

  int num_cols_pts = -1;
  std::vector<std::vector<double>> points;
  if (!readPoints(argv[3], num_cols_pts, points) || num_cols_pts != n) {
    std::printf("ERROR: could not read points from %s (or wrong number of columns)\n", argv[3]);
    return 2;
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

  // Check each cut on each point
  int num_cuts = 0, num_bad_cuts = 0, num_removed_points = 0;
  std::vector<bool> removed(points.size(), false);
  for (size_t round = 0; round < cuts_by_round.size(); round++) {
    const OsiCuts& cuts = cuts_by_round[round];
    for (int c = 0; c < cuts.sizeRowCuts(); c++) {
      num_cuts++;
      const OsiRowCut* cut = cuts.rowCutPtr(c);
      const int nnz = cut->row().getNumElements();
      const int* ind = cut->row().getIndices();
      const double* el = cut->row().getElements();
      double max_abs_coeff = 0.;
      for (int k = 0; k < nnz; k++) max_abs_coeff = std::max(max_abs_coeff, std::abs(el[k]));
      const double rhs = cut->lb();
      const double tol = 1e-6 * std::max({1., std::abs(rhs), max_abs_coeff});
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
        num_bad_cuts++;
        if (num_bad_cuts > 5) continue; // print details for the first few cuts only
        std::printf("FAIL: round %zu cut %d (%s) removes %d of %zu points; worst: point %zu, violation %g (rhs %g, tol %g)\n",
            round, c, (c < (int) info.rounds[round].obj_type.size()) ? info.rounds[round].obj_type[c].c_str() : "?",
            num_removed, points.size(), worst_point, worst, rhs, tol);
      }
    }
  }
  for (bool r : removed) num_removed_points += r;

  std::printf("%s: %d cuts, %zu points, %d cuts remove a point, %d points removed\n",
      (num_bad_cuts == 0) ? "PASS" : "FAIL", num_cuts, points.size(), num_bad_cuts, num_removed_points);
  return (num_bad_cuts == 0) ? 0 : 1;
}
