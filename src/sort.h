/* sort: glibc's qsort, so that ties come out in the same order on every
 * platform.  MAFFT calls qsort with comparators that have ties (equal
 * scores) or are not even consistent (differences truncated to int), so
 * the result depends on the algorithm; upstream on Linux uses glibc's
 * top-down merge sort (msort.c), which other C libraries do not. */
#ifndef CMAFFT_SORT_H
#define CMAFFT_SORT_H

#include <stddef.h>

void glibc_qsort( void *base, size_t n, size_t size, int (*cmp)( const void *, const void * ) );

#endif
