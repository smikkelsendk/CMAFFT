/* parttree: --parttree / --dpparttree (MAFFT's splittbfast).
 *
 * The sequences are split recursively: a few representatives are picked
 * (the one with the highest self score, the most distant one, then random
 * ones), clustered with UPGMA, every other sequence joins its nearest
 * representative, and each part is split again until it has one sequence
 * or only identical ones.  On the way back up, the parts are aligned along
 * the representatives' trees.  Distances are shared 6-tuples, or global DP
 * scores with --dpparttree (and on the second pass, which reads the first
 * pass's alignment, sum-of-pairs scores of that alignment).
 *
 * Derived from MAFFT (Copyright (c) 2009 Kazutaka Katoh, BSD license).
 */
#ifndef CMAFFT_PARTTREE_H
#define CMAFFT_PARTTREE_H

#include "scoring.h"

typedef struct {
	int doalign;        /* -U: DP distances (--dpparttree) */
	int fromaln;        /* -Z: the input is an alignment; distances from it */
	int picksize;       /* -p: representatives per split (< 2: 50) */
	int classsize;      /* -s: --groupsize (< 0: no groups) */
	int reorder;        /* no -x: output in tree order */
	int nevermemsave;   /* -N */
	int legacygapcost;  /* -L */
	double sueff;       /* -X: linkage of the representatives' tree */
	int nthreads;       /* the group alignments in parallel (not upstream's) */
} parttree_opts;

void parttree_opts_default( parttree_opts *o );

/* One splittbfast run.  name/seq (nseq entries, malloc'd) are the input as
 * read by the stage; on success they are replaced by the output records in
 * output order (titles may get a "Group-N " prefix with a group size) and
 * 0 is returned.  On an input error a message goes to stderr and -1 is
 * returned. */
int parttree_run( const parttree_opts *o, const scoring *sc, int nseq, char **name, char **seq );

#endif
