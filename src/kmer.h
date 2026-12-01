/* kmer: k-mer (6-tuple) distances between unaligned sequences. */
#ifndef CMAFFT_KMER_H
#define CMAFFT_KMER_H

#include "scoring.h"

/* Upper-triangular distance matrix (see halfmtx.h) from shared 6-tuples.
 * Gaps in seq are ignored.  *nunknown counts residues outside the reduced
 * alphabet.  Progress goes to stderr, as upstream.  Rows are computed by
 * nthreads threads (parallel.h). */
double **kmer_distance_matrix( const scoring *sc, int nseq, char **seq, int *nunknown, int nthreads );

#endif
