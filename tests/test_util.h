#ifndef TEST_UTIL_H
#define TEST_UTIL_H

#include <math.h>
#include <stdio.h>

static int checks_run = 0;
static int checks_failed = 0;

#define CHECK(cond, msg)                                              \
    do {                                                              \
        checks_run++;                                                 \
        if (!(cond)) {                                                \
            checks_failed++;                                          \
            printf("FAIL %s:%d: %s\n", __FILE__, __LINE__, msg);      \
        }                                                             \
    } while (0)

#define CHECK_CLOSE(actual, expected, tol, msg)                       \
    do {                                                              \
        checks_run++;                                                 \
        double a_ = (actual), e_ = (expected);                        \
        if (!(fabs(a_ - e_) <= (tol))) {                              \
            checks_failed++;                                          \
            printf("FAIL %s:%d: %s (got %.10g, want %.10g)\n",        \
                   __FILE__, __LINE__, msg, a_, e_);                  \
        }                                                             \
    } while (0)

#endif /* TEST_UTIL_H */
