#ifndef MINICALO_TEST_UTIL_H
#define MINICALO_TEST_UTIL_H

/*
 * Tiny dependency-free test harness used by all MiniCalo test binaries.
 * Each test function returns 0 on success and 1 on failure.
 */

#include <inttypes.h>
#include <math.h>
#include <stdio.h>

#define TEST_ASSERT(cond)                                                      \
    do {                                                                       \
        if (!(cond)) {                                                         \
            fprintf(stderr, "FAIL %s:%d: %s\n", __FILE__, __LINE__, #cond);    \
            return 1;                                                          \
        }                                                                      \
    } while (0)

#define TEST_ASSERT_MSG(cond, msg)                                             \
    do {                                                                       \
        if (!(cond)) {                                                         \
            fprintf(stderr, "FAIL %s:%d: %s (%s)\n", __FILE__, __LINE__,       \
                    #cond, (msg));                                             \
            return 1;                                                          \
        }                                                                      \
    } while (0)

#define TEST_ASSERT_NEAR(actual, expected, tolerance)                          \
    do {                                                                       \
        double test_a = (actual);                                              \
        double test_e = (expected);                                            \
        double test_t = (tolerance);                                           \
        if (!(fabs(test_a - test_e) <= test_t)) {                              \
            fprintf(stderr,                                                    \
                    "FAIL %s:%d: %s = %.17g, expected %.17g +/- %.3g\n",       \
                    __FILE__, __LINE__, #actual, test_a, test_e, test_t);      \
            return 1;                                                          \
        }                                                                      \
    } while (0)

#define TEST_ASSERT_U64_EQ(actual, expected)                                   \
    do {                                                                       \
        uint64_t test_a = (uint64_t)(actual);                                  \
        uint64_t test_e = (uint64_t)(expected);                                \
        if (test_a != test_e) {                                                \
            fprintf(stderr,                                                    \
                    "FAIL %s:%d: %s = 0x%016" PRIx64 ", expected 0x%016"       \
                    PRIx64 "\n",                                               \
                    __FILE__, __LINE__, #actual, test_a, test_e);              \
            return 1;                                                          \
        }                                                                      \
    } while (0)

#define TEST_RUN(fn)                                                           \
    do {                                                                       \
        int test_rc = (fn)();                                                  \
        if (test_rc != 0) {                                                    \
            fprintf(stderr, "FAILED: %s\n", #fn);                              \
            return test_rc;                                                    \
        }                                                                      \
        printf("ok %s\n", #fn);                                                \
    } while (0)

#endif /* MINICALO_TEST_UTIL_H */
