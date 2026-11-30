/* progressive: FFT-NS / NW-NS progressive alignment (MAFFT's disttbfast). */
#ifndef CMAFFT_PROGRESSIVE_H
#define CMAFFT_PROGRESSIVE_H

#include "scoring.h"

typedef struct {
	int nguidetree;     /* guide trees to build (FFT-NS-1: 1, FFT-NS-2: 2) */
	int use_fft;        /* FFT anchoring when the groups are long enough */
	int force_fft;      /* FFT anchoring for every merge */
	double sueff;       /* linkage mix for the guide tree (-X), default 0.1 */
	int nevermemsave;   /* never switch to the linear-memory aligner */
	int outgap;         /* score terminal gaps (0 = MAFFT's default -O) */
	int unweighted;     /* --unweight: all sequence weights 1.0 */
	int legacygapcost;  /* --leavegappyregion */
} progressive_opts;

void progressive_opts_default( progressive_opts *o );

/* Align nseq sequences (gaps in the input are removed).  On success returns
 * 0, sets *aln to nseq malloc'd aligned sequences and *order to the leaf
 * order of the last guide tree (NULL for a single sequence). */
int progressive_align( const progressive_opts *o, const scoring *sc, int nseq, char **seq,
                       char ***aln, int **order );

#endif
