/* refine: iterative refinement of an alignment (FFT-NS-i, NW-NS-i).
 *
 * Replaces MAFFT's dndpre (distances from the alignment) and dvtditr /
 * TreeDependentIteration (tree-dependent restricted partitioning).
 *
 * Derived from MAFFT (Copyright (c) 2009 Kazutaka Katoh, BSD license).
 */
#ifndef CMAFFT_REFINE_H
#define CMAFFT_REFINE_H

#include "scoring.h"

typedef struct {
	int niter;              /* -I: maximum number of iterations */
	double sueff;           /* -X: linkage mix of the guide tree */
	double minimumweight;   /* -W: lower bound of a sequence weight */
	int unweighted;         /* -u: all weights 1 */
	int legacygapcost;      /* -L */
	int nevermemsave;       /* -N */
} refine_opts;

void refine_opts_default( refine_opts *o );

/* dndpre: distances between the aligned sequences,
 *   maxdist * ( 1 - score(i,j) / min( score(i,i), score(j,j) ) ),
 * rounded to three decimals as upstream's hat2 file does.  Returns an
 * upper-triangular matrix (halfmtx.h). */
double **refine_distance_matrix( const scoring *sc, int nseq, char **aln, int maxdist );

/* dvtditr: refine the alignment aln (nseq rows of equal length) along a
 * guide tree built from dist (consumed).  On return *out holds nseq
 * malloc'd rows and *order the leaf order of the guide tree. */
void refine_alignment( const refine_opts *o, const scoring *sc, int nseq, char **aln, double **dist,
                       char ***out, int **order );

#endif
