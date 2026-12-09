/**
 * @file VPCError.hpp
 * @brief Errors as exceptions: VPCError, fail, and verify
 *
 * Library code calls #fail (or #verify) instead of exit(1), so that a program using the library
 * can catch the error and go on (e.g., to the next instance).
 * The vpc binary catches it in main, records the message, and returns 1, as exit(1) did.
 *
 * Header-only, so that it needs no change to the build.
 */
#pragma once

#include <cstdlib> // abort
#include <iostream> // cerr
#include <stdexcept> // runtime_error
#include <string>

/// @brief Error raised by VPC code instead of calling exit(1)
class VPCError : public std::runtime_error {
public:
  /**
   * @param msg The error message.
   * @param already_logged Set to true when \p msg was already printed to stderr (e.g., by error_msg)
   *   and written to the log (by writeErrorToLog) where the error was raised, so that whoever catches
   *   the error does not record it a second time.
   */
  explicit VPCError(const std::string& msg, const bool already_logged = false)
    : std::runtime_error(msg), already_logged_(already_logged) {}

  /// @brief Whether the message was already printed and logged where the error was raised
  bool alreadyLogged() const { return already_logged_; }

private:
  bool already_logged_;
}; /* VPCError */

/**
 * @brief Throw a VPCError with message \p msg.
 * @details Use in place of exit(1). See VPCError::VPCError for \p already_logged.
 */
[[noreturn]] inline void fail(const std::string& msg, const bool already_logged = false) {
  throw VPCError(msg, already_logged);
} /* fail */

/**
 * @brief Call #fail with message \p msg if \p condition is false.
 * @details If \p catchable is false, print \p msg to stderr and abort instead
 * (for an error that should stop the program with a core dump; in the vpc binary,
 * the SIGABRT handler then writes a generic signal line to the log and exits with code 1;
 * \p msg itself goes only to stderr).
 * A catchable error is not printed where it is raised: the caller (e.g., main) prints e.what().
 */
inline void verify(const bool condition, const std::string& msg = "", const bool catchable = true) {
  if (condition) {
    return;
  }
  if (catchable) {
    fail(msg);
  }
  std::cerr << msg << std::endl;
  std::abort();
} /* verify */
