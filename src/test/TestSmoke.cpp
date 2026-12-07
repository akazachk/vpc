/**
 * @file TestSmoke.cpp
 * @brief Smoke test for the unit-test build: read an instance with the project's own code and solve its LP relaxation
 */
#include <cstdio>

#include "catch.hpp"
#include "TestUtility.hpp"

#include <OsiSolverInterface.hpp>

#include "SolverHelper.hpp" // initializeSolver

TEST_CASE("bm23 is read and its LP relaxation is solved", "[smoke]") {
  const std::string filename = requireInstance("bm23.mps.gz");

  OsiSolverInterface* solver = nullptr;
  initializeSolver(solver, filename, 0, 60., NULL);
  REQUIRE(solver != nullptr);

  CHECK(solver->getNumCols() == 27);
  CHECK(solver->getNumRows() == 20);
  CHECK(solver->getNumIntegers() == 27);

  solver->initialSolve();
  REQUIRE(solver->isProvenOptimal());
  CHECK(solver->getObjValue() == Approx(20.570921763235571).epsilon(1e-9));

  delete solver;
}
