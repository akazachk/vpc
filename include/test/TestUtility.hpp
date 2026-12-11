/**
 * @file TestUtility.hpp
 * @brief Helpers shared by the Catch2 unit tests (src/test/Test*.cpp)
 */
#pragma once

#include <cstdlib> // getenv
#include <string>

#include "catch.hpp"
#include "utility.hpp" // fexists

#ifndef VPC_PROJ_DIR
#define VPC_PROJ_DIR "."
#endif

/// @brief Root of the vpc repository: the environment variable VPC_DIR if set, else the directory the tests were built in
inline std::string testProjDir() {
  const char* env = std::getenv("VPC_DIR");
  return (env && env[0] != '\0') ? std::string(env) : std::string(VPC_PROJ_DIR);
}

/// @brief Directory of the test instances (MIPLIB 2 set)
inline std::string testInstanceDir() {
  return testProjDir() + "/data/instances/original/miplib2";
}

/**
 * @brief Full path of instance \p name (e.g., "bm23.mps.gz") in #testInstanceDir
 * @details Fails the current test (not skips it) when the file is missing.
 */
inline std::string requireInstance(const std::string& name) {
  // A name under test/ (e.g., test/bm23_negL.mps.gz) is in the repository's test directory
  const std::string path = (name.rfind("test/", 0) == 0) ? testProjDir() + "/" + name : testInstanceDir() + "/" + name;
  if (!fexists(path.c_str())) {
    FAIL("Test instance is missing: " << path
        << " (set VPC_DIR to the root of the vpc repository)");
  }
  return path;
}
