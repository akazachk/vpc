/**
 * @file test_cut_finite.cpp
 * @brief Unit test for isFiniteValue / isCutFinite (CutHelper.hpp)
 *
 * These are the checks that the Gurobi user cut callback runs before it passes a cut to Gurobi.
 * Header-only, so no library is needed. Build and run with `make unit_test_cut_finite`,
 * which always compiles it with -O3 -ffast-math (the release flags under which std::isfinite
 * can be folded to true), or directly, e.g.:
 *   g++ -std=c++17 -O3 -ffast-math -Iinclude/common test/test_cut_finite.cpp -o test_cut_finite
 */
#include <cfloat>
#include <cstdio>
#include <cstdlib>
#include <limits>
#include <string>
#include <vector>

#include "CutHelper.hpp"

namespace {
int num_failures = 0;

void check(bool cond, const std::string& what) {
  if (!cond) {
    std::printf("FAIL: %s\n", what.c_str());
    num_failures++;
  }
}

bool contains(const std::string& str, const std::string& sub) {
  return str.find(sub) != std::string::npos;
}
} // namespace

int main() {
  // Make NaN and infinity at run time too, so the compiler cannot fold the checks
  volatile double zero = 0.;
  const double nan_runtime = zero / zero;
  const double inf_runtime = std::strtod("inf", NULL);
  const double nan_const = std::numeric_limits<double>::quiet_NaN();
  const double inf_const = std::numeric_limits<double>::infinity();

  // isFiniteValue
  check(isFiniteValue(0.), "0 is finite");
  check(isFiniteValue(-1.5), "-1.5 is finite");
  check(isFiniteValue(DBL_MAX), "DBL_MAX is finite");
  check(isFiniteValue(-DBL_MAX), "-DBL_MAX is finite");
  check(isFiniteValue(DBL_MIN / 4.), "subnormal is finite");
  check(isFiniteValue(1e100), "1e100 is finite");
  check(!isFiniteValue(nan_runtime), "NaN (0/0) is not finite");
  check(!isFiniteValue(-nan_runtime), "-NaN is not finite");
  check(!isFiniteValue(nan_const), "quiet NaN is not finite");
  check(!isFiniteValue(inf_runtime), "inf (strtod) is not finite");
  check(!isFiniteValue(-inf_runtime), "-inf (strtod) is not finite");
  check(!isFiniteValue(inf_const), "numeric_limits infinity is not finite");

  const std::vector<int> ind = {3, 7, 11};
  std::string reason;

  // A finite cut
  {
    const std::vector<double> vals = {1., -2.5, 1e-9};
    reason = "unchanged";
    check(isCutFinite(3, ind.data(), vals.data(), 4., &reason), "finite cut is finite");
    check(reason == "unchanged", "reason is not set for a finite cut");
    check(isCutFinite(3, ind.data(), vals.data(), -DBL_MAX), "finite cut with rhs -DBL_MAX is finite");
    check(isCutFinite(0, NULL, NULL, 0.), "empty cut with finite rhs is finite");
  }

  // NaN coefficient: reports the column
  {
    const std::vector<double> vals = {1., nan_runtime, 2.};
    reason.clear();
    check(!isCutFinite(3, ind.data(), vals.data(), 4., &reason), "NaN coefficient is not finite");
    check(contains(reason, "column 7") && contains(reason, "nan"), "reason names column 7 and nan: " + reason);
    check(!isCutFinite(3, ind.data(), vals.data(), 4.), "NaN coefficient, no reason pointer");
  }

  // Infinite coefficients: the first one is reported
  {
    const std::vector<double> vals = {-inf_runtime, inf_runtime, 2.};
    reason.clear();
    check(!isCutFinite(3, ind.data(), vals.data(), 4., &reason), "infinite coefficient is not finite");
    check(contains(reason, "column 3") && contains(reason, "-inf"), "reason names column 3 and -inf: " + reason);
  }

  // No indices: the position is reported
  {
    const std::vector<double> vals = {1., 2., inf_const};
    reason.clear();
    check(!isCutFinite(3, NULL, vals.data(), 4., &reason), "infinite coefficient without indices");
    check(contains(reason, "coefficient 2") && contains(reason, "inf"), "reason names position 2: " + reason);
  }

  // Non-finite right-hand side
  {
    const std::vector<double> vals = {1., 2., 3.};
    reason.clear();
    check(!isCutFinite(3, ind.data(), vals.data(), inf_runtime, &reason), "infinite rhs is not finite");
    check(contains(reason, "right-hand side") && contains(reason, "inf"), "reason names the rhs (inf): " + reason);
    reason.clear();
    check(!isCutFinite(3, ind.data(), vals.data(), nan_runtime, &reason), "NaN rhs is not finite");
    check(contains(reason, "right-hand side") && contains(reason, "nan"), "reason names the rhs (nan): " + reason);
    check(!isCutFinite(0, NULL, NULL, nan_const), "empty cut with NaN rhs is not finite");
  }

  if (num_failures == 0) {
    std::printf("test_cut_finite: all checks passed.\n");
    return 0;
  }
  std::printf("test_cut_finite: %d check(s) failed.\n", num_failures);
  return 1;
}
