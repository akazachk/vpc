/**
 * @file eigen.cpp
 * @author A. M. Kazachkov
 * @date 2023-08-04
 *
 * Ported from akazachk/strengthening@2a93eb6 (src/utility/eigen.cpp).
 * Changes from there: failures return false instead of exiting; the dense-matrix and rank helpers are left out.
 * Compiled only with the build flag USE_EIGEN (make USE_EIGEN=1 EIGEN_DIR=/path/to/eigen3).
 */
#include "eigen.hpp"

#ifdef USE_EIGEN
// COIN-OR
#include <CoinPackedMatrix.hpp>
#include <OsiSolverInterface.hpp>

// Project
#include "utility.hpp" // isVal, error_msg

// Eigen library
#include <Eigen/Sparse>
#include <Eigen/SparseLU>

namespace {
void prepareRow(
    /// [out] Eigen::Triplet<double> that we are updating
    std::vector<Eigen::Triplet<double> >& tripletList,
    /// [in] sparse matrix from COIN-OR, in row-major form
    const CoinPackedMatrix* const mat,
    /// [in] row we are inserting
    const int row,
    /// [in] row in which to insert this value
    const int tmp_row) {
  const int* cols = mat->getIndices();
  const double* elem = mat->getElements();

  const int start = mat->getVectorFirst(row);
  const int end = mat->getVectorLast(row);
  for (int ind = start; ind < end; ind++) {
    tripletList.push_back(Eigen::Triplet<double>(tmp_row, cols[ind], elem[ind]));
  }
} /* prepareRow */

/// Rows \p rows (sorted) of \p mat followed by one unit row per column in \p cols
void createEigenMatrix(
    /// [out] sparse matrix, in row-major form
    Eigen::SparseMatrix<double,Eigen::RowMajor>& M,
    /// [in] sparse matrix from COIN-OR, in row-major form
    const CoinPackedMatrix* const mat,
    /// [in] set of rows that we want to consider (sorted)
    const std::vector<int>& rows,
    /// [in] set of variable bounds we want to explicitly use
    const std::vector<int>& cols) {
  const int num_cols = mat->getNumCols();
  const int num_selected_rows = rows.size() + cols.size();

  M.resize(num_selected_rows, num_cols);
  std::vector<Eigen::Triplet<double> > tripletList;
  tripletList.reserve(mat->getNumElements() + cols.size());
  unsigned tmp_ind = 0;
  for (int row = 0; row < mat->getNumRows(); row++) {
    if (tmp_ind < rows.size() && rows[tmp_ind] == row) {
      prepareRow(tripletList, mat, row, tmp_ind);
      tmp_ind++;
    }
  }

  // Add explicit column bound rows
  // We *do not* ``complement'' the upper bounded variables because we would then have to
  // also complement ``alpha'' when we use it for the right-hand side;
  // these two negations cancel each other out
  for (const int& col : cols) {
    tripletList.push_back(Eigen::Triplet<double>(tmp_ind, col, 1.0));
    tmp_ind++;
  }

  M.setFromTriplets(tripletList.begin(), tripletList.end());
  M.makeCompressed();
} /* createEigenMatrix */
} // namespace

/// @details The nonbasic rows and columns of the optimal basis of \p term_solver form an n x n matrix;
/// the multipliers on them are the solution of the transposed system with right-hand side the cut coefficients.
/// The multipliers on basic rows and columns are left at zero.
bool calculateCertificateEigen(
    /// [out] Farkas multipliers (vector of length m + n; entries outside \p rows and \p cols are not changed)
    TermCutCertificate& v,
    /// [in] number of nonzero cut coefficients
    const int num_elem,
    /// [in] indices of nonzero cut coefficients
    const int* const ind,
    /// [in] nonzero cut coefficients
    const double* const coeff,
    /// [in] LP solver corresponding to disjunctive term
    OsiSolverInterface* const term_solver,
    /// [in] nonbasic rows (sorted)
    const std::vector<int>& rows,
    /// [in] nonbasic columns
    const std::vector<int>& cols,
    /// [in] logfile for error printing
    FILE* const logfile) {
  const int num_cols = term_solver->getNumCols();
  if ((int) (rows.size() + cols.size()) != num_cols) {
    warning_msg(warnstring,
        "calculateCertificateEigen: %d nonbasic rows and columns, but %d columns.\n",
        (int) (rows.size() + cols.size()), num_cols);
    return false;
  }

  Eigen::SparseMatrix<double,Eigen::RowMajor> A;
  createEigenMatrix(A, term_solver->getMatrixByRow(), rows, cols);

  // Right-hand side is the cut coefficients
  Eigen::VectorXd b(num_cols);
  b.setZero();
  for (int tmp_ind = 0; tmp_ind < num_elem; tmp_ind++) {
    b(ind[tmp_ind]) = coeff[tmp_ind];
  }

  Eigen::SparseMatrix<double> At = A.transpose();
  Eigen::SparseLU<Eigen::SparseMatrix<double> > solver;
  solver.compute(At);
  if (solver.info() != Eigen::Success) {
    warning_msg(warnstring, "calculateCertificateEigen: failed to create decomposition.\n");
    return false;
  }
  Eigen::VectorXd x = solver.solve(b);
  if (solver.info() != Eigen::Success) {
    warning_msg(warnstring, "calculateCertificateEigen: solving failed.\n");
    return false;
  }

  int tmp_ind = 0;
  for (const int& row : rows) {
    v[row] = x(tmp_ind);
    tmp_ind++;
  }
  for (const int& col : cols) {
    v[term_solver->getNumRows() + col] = x(tmp_ind);
    tmp_ind++;
  }
  return true;
} /* calculateCertificateEigen */

#endif // USE_EIGEN
