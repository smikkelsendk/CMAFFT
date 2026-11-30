/* dpalign: dynamic-programming aligners.
 *
 * Global-state-free ports of MAFFT's group-to-group aligners.  All scratch
 * memory lives in a dp_workspace (one per thread); scoring parameters come
 * from a scoring struct and an explicit 26x26 substitution matrix (the
 * "dynamic matrix", n_dis_consweight_multi unless position-specific).
 *
 * Derived from MAFFT (Copyright (c) 2009 Kazutaka Katoh, BSD license).
 */
#ifndef CMAFFT_DPALIGN_H
#define CMAFFT_DPALIGN_H

#include "scoring.h"

typedef struct dp_workspace dp_workspace;

dp_workspace *dp_workspace_new( void );
void dp_workspace_free( dp_workspace *ws );

/* Global alignment of two single sequences (MAFFT's G__align11).
 * seq1/seq2 are overwritten with the aligned strings; both buffers must hold
 * alloclen characters.  headgp/tailgp: score terminal gaps (1) or not (0).
 * Returns the alignment score. */
double dp_align11( dp_workspace *ws, const scoring *sc, double dyn[26][26],
                   char *seq1, char *seq2, int alloclen, int headgp, int tailgp, char gapchar );

#endif
