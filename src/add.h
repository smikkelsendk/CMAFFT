/* add: helpers for adding sequences to an existing alignment (--add,
 * --keeplength), ported from MAFFT's addfunctions.c.
 *
 * The existing alignment keeps its columns: when an added sequence needs
 * a new column, it is aligned with gaps written as '=' (the "new gap"
 * character), and the same new columns are then inserted into every
 * sequence that is already aligned.
 *
 * Derived from MAFFT (Copyright (c) 2009 Kazutaka Katoh, BSD license).
 */
#ifndef CMAFFT_ADD_H
#define CMAFFT_ADD_H

#include "scoring.h"
#include "dpalign.h"
#include "tree.h"

/* commongappick(): drop the columns in which all n sequences have '-' */
void add_commongappick( int n, char **seq );

/* findcommongaps(): gapmap[p] = number of all-gap columns before the p-th
 * other column (gapmap has strlen(seq[0])+1 entries) */
void add_findcommongaps( int n, char **seq, int *gapmap );

/* adjustgapmap(): extend gapmap to the aligned group (new '=' columns get 0) */
void add_adjustgapmap( int newlen, int *gapmap, const char *seq );

/* restorecommongaps(): put the all-gap columns removed from the groups
 * ex1/ex2 (member lists ending in -1) back; n0 = sequences outside them */
void add_restorecommongaps( int njob, int n0, char **seq, const int *ex1, const int *ex2,
                            int *gapmap, int alloclen, char gapchar );

/* findnewgaps(): gaplen[p] = number of '=' columns before the p-th other
 * column of seq[rep] */
void add_findnewgaps( int n, int rep, char **seq, int *gaplen );

/* insertnewgaps(): insert the new columns into every already aligned
 * sequence outside ex1/ex2.  Where a new column meets columns of the other
 * sequences that were gaps in the groups, those parts are aligned with
 * each other (profilealignment) through ws, with the aligner of alg
 * ('A' = A__align, 'M' = MSalignmm); legacygapcost: --leavegappyregion. */
void add_insertnewgaps( dp_workspace *ws, const scoring *sc, int njob, const int *alreadyaligned, char **seq,
                        const int *ex1, const int *ex2, const int *gaplen, const int *gapmap,
                        int alloclen, char alg, char gapchar, int legacygapcost );

/* eq2dashmatometehayaku(): '=' -> '-' in the columns where s[0] has '=' */
void add_eq2dash( char **s, int n );

/* recordoriginalgaps(): '-' for the columns that are all gaps in s[0..n),
 * 'o' otherwise; out holds strlen(s[0])+1 bytes */
void add_recordoriginalgaps( char *out, int n, char **s );

/* restoreoriginalgaps(): re-insert those all-gap columns into seq[0..n) */
void add_restoreoriginalgaps( int n, char **seq, const char *originalgaps );

/* A deletion made by deletenewinsertions_whole: len residues of an added
 * sequence starting at residue pos (0-origin, ungapped). */
typedef struct { int pos, len; } add_gappos;

/* deletenewinsertions_whole(): drop the columns that are gaps in all of
 * the on sequences oseq (the residues of the an added sequences aseq in
 * them are deleted).  deletelist (may be NULL) receives, per added
 * sequence, the deletions, terminated by pos == -1.  Returns the number of
 * columns removed. */
int add_deletenewinsertions_whole( int on, int an, char **oseq, char **aseq, add_gappos **deletelist );

/* --add: which merges of the guide tree to do (disttbfast's and tbfast's
 * mergeoralign, one entry per step).  'n': both sides are already
 * aligned, skip; '2': side 1 consists of added sequences only, insert it
 * into the alignment of side 0; 'w': both sides consist of added
 * sequences, an ordinary merge.  members: guide_tree_members(). */
void add_merge_plan( int nseq, int nadd, const guide_step *steps, int **members, char *mergeoralign );

/* --addprofile: '1' / '2' where side 0 / side 1 holds exactly the added
 * sequences (samemember), 'n' everywhere else.  Returns 0 if no branch
 * qualifies (the added sequences are not a cluster of the tree). */
int add_profile_plan( int nseq, int nadd, const guide_step *steps, int **members, char *mergeoralign );

#endif
