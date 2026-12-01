/* spscore: sum-of-pairs scores of aligned sequences.
 *
 * Ports of naivepairscore11 / naivepairscorefast and intergroup_score from
 * MAFFT's mltaln9.c.  The order of floating point additions is upstream's.
 *
 * Derived from MAFFT (Copyright (c) 2009 Kazutaka Katoh, BSD license).
 */
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#include "spscore.h"

/* All scores here are integers, so the sums are exact and are kept in
 * integers (any order gives the same, exactly representable, double). */
double sp_pairscore( const scoring *sc, const char *seq1, const char *seq2, int penal )
{
	const unsigned char *a = (const unsigned char *)seq1, *b = (const unsigned char *)seq2;
	long long v = 0;

	/* naivepairscore11 on the strings without their common gap columns
	 * (commongappickpair), walked here in place: a gap run in the
	 * compacted string is a run of gaps in that sequence here */
	for( ;; )
	{
		while( *a == '-' && *b == '-' ) { a++; b++; }
		if( !*a ) break;
		if( *a == '-' )
		{
			v += penal;
			while( *a == '-' ) { a++; b++; }
			continue;
		}
		if( *b == '-' )
		{
			v += penal;
			while( *b == '-' ) { a++; b++; }
			continue;
		}
		v += sc->amino_dis[*a++][*b++];
	}
	return (double)v;
}

/* one pair of intergroup_score; T is the type of the sum */
#define INTERGROUP_PAIR( T, dis, pen ) do { \
	T tmpscore = 0; \
	for( k=0; k<len; k++ ) \
	{ \
		ms1 = (unsigned char)mseq1[k]; \
		ms2 = (unsigned char)mseq2[k]; \
		if( ms1 == '-' && ms2 == '-' ) continue; \
		tmpscore += dis[ms1][ms2]; \
		if( ms1 == '-' ) \
		{ \
			tmpscore += pen; \
			tmpscore += dis[ms1][ms2];   /* sic: counted twice */ \
			while( ( ms1 = (unsigned char)mseq1[++k] ) == '-' ) \
				tmpscore += dis[ms1][ms2]; \
			k--; \
			if( k > len2 ) break; \
			continue; \
		} \
		if( ms2 == '-' ) \
		{ \
			tmpscore += pen; \
			tmpscore += dis[ms1][ms2]; \
			while( ( ms2 = (unsigned char)mseq2[++k] ) == '-' ) \
				tmpscore += dis[ms1][ms2]; \
			k--; \
			if( k > len2 ) break; \
			continue; \
		} \
	} \
	value += (double)tmpscore * efficient; \
} while( 0 )

double sp_intergroup_score( const scoring *sc, char **seq1, char **seq2, const double *eff1, const double *eff2,
                            int clus1, int clus2, int len )
{
	int i, j, k, len2 = len - 2;
	unsigned char ms1, ms2;
	double efficient, value = 0.0;

	for( i=0; i<clus1; i++ )
	{
		for( j=0; j<clus2; j++ )
		{
			const char *mseq1 = seq1[i], *mseq2 = seq2[j];
			efficient = eff1[i] * eff2[j];
			if( sc->dis_integral )
				INTERGROUP_PAIR( long long, sc->amino_dis_cw_int, (long long)sc->penalty );
			else
				INTERGROUP_PAIR( double, sc->amino_dis_consweight_multi, (double)sc->penalty );
		}
	}
	return value;
}
