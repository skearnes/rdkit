//
//  Copyright (C) 2026 RDKit contributors
//
//   @@ All Rights Reserved @@
//  This file is part of the RDKit.
//  The contents are covered by the terms of the BSD license
//  which is included in the file license.txt, found at the root
//  of the RDKit source tree.
//
// Fails an RDMol test case that starts a thread but lacks the [threads] tag.
// The rdmol-tsan CI job runs only the tagged cases under ThreadSanitizer, so an
// untagged case that starts threads would have its races go unreported.
//
// The check replaces pthread_create, through which std::thread and
// std::async start every thread, whether in a test or in a library it calls.
// glibc's dynamic linker resolves every library's call to a definition in
// the executable, as macOS's does not, and sanitizers define pthread_create
// themselves, so the check builds only with glibc and no sanitizer.
#include <catch2/catch_all.hpp>

#if defined(__has_feature)
#if __has_feature(address_sanitizer) || __has_feature(thread_sanitizer) || \
    __has_feature(memory_sanitizer)
#define RDK_V2_SANITIZED
#endif
#endif
#if defined(__SANITIZE_ADDRESS__) || defined(__SANITIZE_THREAD__)
#define RDK_V2_SANITIZED
#endif

#if defined(__GLIBC__) && !defined(RDK_V2_SANITIZED)
#include <dlfcn.h>
#include <pthread.h>

#include <algorithm>
#include <atomic>
#include <cstdlib>
#include <iostream>

namespace {
//! Set while a test case without the [threads] tag runs, and cleared at its
//! first thread so that each such case fails once.
std::atomic<bool> threadsForbidden{false};

class ThreadsTagListener : public Catch::EventListenerBase {
 public:
  using Catch::EventListenerBase::EventListenerBase;

  // Calls from other libraries reach this file's pthread_create only if the
  // executable exports it, which a static link does not. Rather than let
  // every test case pass unchecked, the run stops.
  void testRunStarting(const Catch::TestRunInfo &) override {
    if (dlsym(RTLD_DEFAULT, "pthread_create") !=
        reinterpret_cast<void *>(&pthread_create)) {
      std::cerr << "catch_threads_tag.cpp: the executable's pthread_create "
                   "is not the one other libraries call, so test cases that "
                   "start threads cannot be checked for the [threads] tag.\n";
      std::abort();
    }
  }

  void testCaseStarting(const Catch::TestCaseInfo &info) override {
    // Tags compare without regard to case.
    const Catch::Tag threads(Catch::StringRef("threads"));
    threadsForbidden = std::none_of(
        info.tags.begin(), info.tags.end(),
        [&threads](const Catch::Tag &tag) { return tag == threads; });
  }

  void testCaseEnded(const Catch::TestCaseStats &) override {
    threadsForbidden = false;
  }
};

CATCH_REGISTER_LISTENER(ThreadsTagListener)
}  // namespace

extern "C" int pthread_create(pthread_t *thread, const pthread_attr_t *attr,
                              void *(*start)(void *), void *arg) noexcept {
  using Create =
      int (*)(pthread_t *, const pthread_attr_t *, void *(*)(void *), void *);
  static const auto create =
      reinterpret_cast<Create>(dlsym(RTLD_NEXT, "pthread_create"));
  if (threadsForbidden.exchange(false)) {
    FAIL_CHECK(
        "This test case starts a thread, so it needs the [threads] tag, and "
        "its suite needs to be in THREADED_TESTS in "
        ".github/workflows/rdkit-RDMol.yml.");
  }
  return create(thread, attr, start, arg);
}
#endif
