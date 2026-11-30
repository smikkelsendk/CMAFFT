/* spscore: sum-of-pairs scores of aligned sequences.
 *
 * Derived from MAFFT (Copyright (c) 2009 Kazutaka Katoh, BSD license).
 */
#ifndef CMAFFT_SPSCORE_H
#define CMAFFT_SPSCORE_H

#include "scoring.h"

/* Score of two aligned sequences of equal length (MAFFT's naivepairscore11
 * and naivepairscorefast): columns that are gaps in both are dropped, each
 * gap run costs penal once, residue pairs score amino_dis. */
double sp_pairscore( const scoring *sc, const char *seq1, const char *seq2, int penal );

/* Weighted score between two groups of aligned sequences, the first len
 * columns (MAFFT's intergroup_score, with its quirks: a gap run adds the
 * gap-row matrix entries of every gap column, and a run that reaches the
 * last column ends the pair's scan). */
double sp_intergroup_score( const scoring *sc, char **seq1, char **seq2, const double *eff1, const double *eff2,
                            int clus1, int clus2, int len );

#endif
