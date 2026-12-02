/* progressive: FFT-NS / NW-NS progressive alignment (MAFFT's disttbfast). */
#ifndef CMAFFT_PROGRESSIVE_H
#define CMAFFT_PROGRESSIVE_H

#include "scoring.h"
#include "add.h"
#include "merge.h"

typedef struct {
	int nguidetree;     /* guide trees to build (FFT-NS-1: 1, FFT-NS-2: 2) */
	int use_fft;        /* FFT anchoring when the groups are long enough */
	int force_fft;      /* FFT anchoring for every merge */
	double sueff;       /* linkage mix for the guide tree (-X), default 0.1 */
	int nevermemsave;   /* never switch to the linear-memory aligner */
	int outgap;         /* score terminal gaps (0 = MAFFT's default -O) */
	int unweighted;     /* --unweight: all sequence weights 1.0 */
	int legacygapcost;  /* --leavegappyregion */
	int nadd;           /* --add: the last nadd sequences are added to the
	                       alignment formed by the others (disttbfast -I) */
	int keeplength;     /* --keeplength: columns that only the added
	                       sequences fill are deleted again (-Y) */
	int addprofile;     /* with nadd: the added sequences are an alignment
	                       merged as one group (--addprofile; -K clears it) */
	int nthreads;       /* -C N: threads for the distances (0 = none, < 0 = one
	                       per CPU); output does not depend on it */
	int nthreadstb;     /* -C N-M: threads for the progressive tree (M) */
	char *const *treenames; /* --treeout (-t): titles of the sequences; */
	char **newick;          /* then *newick receives the last guide tree (infile.tree) */
	int noalign;        /* -T (--retree 0): stop after the first guide tree;
	                       *aln = NULL, *order set */
	int compact;        /* "very compact" guide tree (--large, --auto on
	                       >= 20000 sequences): nearest-neighbour tree,
	                       O(nseq) memory instead of the distance matrix */
	const merge_table *merge; /* --merge (-H): sub-MSAs kept intact, or NULL */
} progressive_opts;

void progressive_opts_default( progressive_opts *o );

/* Align nseq sequences (gaps in the input are removed, except in the
 * existing alignment with nadd > 0, whose all-gap columns are removed).
 * On success returns 0, sets *aln to nseq malloc'd aligned sequences and
 * *order to the leaf order of the last guide tree (NULL for a single
 * sequence).  With keeplength, *deletelist (if not NULL) receives the
 * residues deleted from each added sequence (see add.h).  With merge,
 * returns 1 (*aln = NULL) if a sub-MSA is not aligned: upstream's
 * disttbfast then stops without output and the script goes on. */
int progressive_align( const progressive_opts *o, const scoring *sc, int nseq, char **seq,
                       char ***aln, int **order, add_gappos ***deletelist );

#endif
