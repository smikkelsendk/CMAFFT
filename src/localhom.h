/* localhom: pairwise alignment constraints (L-INS-i, G-INS-i, E-INS-i).
 *
 * The all-pairs stage records, for every pair of sequences i < j, the
 * gap-free blocks of their pairwise alignment (MAFFT's LocalHom lists).
 * The progressive and refinement stages turn the blocks of the two groups
 * being aligned into a position-by-position bonus matrix ("impmtx") that is
 * added to the profile match scores.
 *
 * Derived from MAFFT (Copyright (c) 2009 Kazutaka Katoh, BSD license).
 */
#ifndef CMAFFT_LOCALHOM_H
#define CMAFFT_LOCALHOM_H

#include "scoring.h"

typedef struct localhom {
	struct localhom *next, *last;
	int start1, end1, start2, end2;   /* ungapped positions, inclusive */
	double opt;                       /* block score; -1 if the pair has none */
	int overlapaa;
	int extended;
	double importance, rimportance;
	char korh;
	int nokori;
} localhom;

/* Upper-half table: t[i][j-i] for 0 <= i <= j < n (t[i][0] is unused). */
localhom **lh_table_new( int n );
void lh_table_free( localhom **t, int n );

/* Rectangular table t[i][j] (n x m), for the existing x added sequences
 * of --addfragments (pairlocalalign -Y). */
localhom **lh_rect_new( int n, int m );
void lh_rect_free( localhom **t, int n, int m );

/* The rectangular table as addsingle sees it after pairlocalalign wrote
 * hat3 ("%7.5f" of opt) and readlocalhomtable_one read it back
 * (opt / 5.8 * 600; only the block fields are kept). */
localhom **lh_rect_hat3_roundtrip( localhom **t, int norg, int nadd );

/* putlocalhom2: record the gap-free blocks of the aligned pair al1/al2
 * (off1/off2: position of the first aligned residue in the ungapped
 * sequences) in the list starting at pt.  Block scores use sc->n_dis. */
void lh_put( const scoring *sc, const char *al1, const char *al2, localhom *pt, int off1, int off2, char korh );

/* Scale every opt (!= -1) by factor (tbfast: opt / 5.8 * 600). */
void lh_table_scale( localhom **t, int n, double num, double den );

/* The table as dvtditr sees it after tbfast wrote it to the hat3 file
 * ("%7.5f" of opt / 600 * 5.8) and dvtditr read it back
 * (readlocalhomtable2_half).  Returns a new table. */
localhom **lh_table_hat3_roundtrip( localhom **t, int n );

/* calcimportance_half: importance of every block, from the sequence
 * weights eff and the number of blocks covering each residue. */
void lh_calc_importance( int nseq, const double *eff, char **seq, localhom **t, int alloclen );

/* fastshrinklocalhom_half / msshrinklocalhom_fast_half: shrink[k1][k2]
 * points to the block list of members mem1[k1], mem2[k2] (NULL without). */
void lh_shrink( const int *mem1, const int *mem2, localhom **t, localhom ***shrink );

/* fillimp: bonus matrix imp[i][j] (lgth1 x lgth2) for the groups seq1/seq2
 * (aligned, with gaps) whose members are orinum1/orinum2.  fastathreshold
 * scales the bonus (-l, 2.7 by default). */
void lh_fill_imp( double **imp, int clus1, int clus2, int lgth1, int lgth2, char **seq1, char **seq2,
                  const double *eff1, const double *eff2, const double *eff1_kozo, const double *eff2_kozo,
                  localhom ***shrink, const int *orinum1, const int *orinum2, double fastathreshold );

/* A square bonus matrix that grows like upstream's impmtx. */
typedef struct {
	double **m;
	int alloclen;
} lh_impmtx;

void lh_imp_reserve( lh_impmtx *im, int lgth1, int lgth2 );
void lh_imp_free( lh_impmtx *im );

#endif
