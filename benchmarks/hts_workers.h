#ifndef PASTA_BENCHMARKS_HTS_WORKERS_H
#define PASTA_BENCHMARKS_HTS_WORKERS_H

#include <errno.h>
#include <limits.h>
#include <stdlib.h>

/* Both C probes accept a nonnegative HTSlib worker count. */
static inline int worker_count(const char *arg) {
    char *end;
    errno = 0;
    long n = strtol(arg, &end, 10);
    if (errno || end == arg || *end || n < 0 || n > INT_MAX) return -1;
    return (int)n;
}

#endif
