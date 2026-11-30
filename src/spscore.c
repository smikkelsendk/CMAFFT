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

double sp_pairscore( const scoring *sc, const char *seq1, const char *seq2, int penal )
{
	size_t len = strlen( seq1 );
	char *s1 = malloc( len + 1 ), *s2 = malloc( len + 1 ), *p1, *p2, *r1, *r2;
	double vali = 0.0;

	if( !s1 || !s2 ) { fprintf( stderr, "cmafft: out of memory\n" ); exit( 1 ); }

	/* drop columns that are gaps in both (commongappickpair; the skip-table
	 * variant commongappickpairfast gives the same strings) */
	for( r1 = s1, r2 = s2; *seq1; seq1++, seq2++ )
	{
		if( *seq1 == '-' && *seq2 == '-' ) continue;
		*r1++ = *seq1;
		*r2++ = *seq2;
	}
	*r1 = *r2 = 0;

	p1 = s1; p2 = s2;
	while( *p1 )
	{
		if( *p1 == '-' )
		{
			vali += (double)penal;
			while( *p1 == '-' ) { p1++; p2++; }
			continue;
		}
		if( *p2 == '-' )
		{
			vali += (double)penal;
			while( *p2 == '-' ) { p1++; p2++; }
			continue;
		}
		vali += (double)sc->amino_dis[(unsigned char)*p1++][(unsigned char)*p2++];
	}
	free( s1 );
	free( s2 );
	return vali;
}

double sp_intergroup_score( const scoring *sc, char **seq1, char **seq2, const double *eff1, const double *eff2,
                            int clus1, int clus2, int len )
{
	int i, j, k, len2 = len - 2;
	unsigned char ms1, ms2;
	double tmpscore, efficient, value = 0.0;
	const double (*dis)[128] = sc->amino_dis_consweight_multi;
	double penalty = (double)sc->penalty;

	for( i=0; i<clus1; i++ )
	{
		for( j=0; j<clus2; j++ )
		{
			const char *mseq1 = seq1[i], *mseq2 = seq2[j];
			efficient = eff1[i] * eff2[j];
			tmpscore = 0.0;
			for( k=0; k<len; k++ )
			{
				ms1 = (unsigned char)mseq1[k];
				ms2 = (unsigned char)mseq2[k];
				if( ms1 == '-' && ms2 == '-' ) continue;
				tmpscore += dis[ms1][ms2];
				if( ms1 == '-' )
				{
					tmpscore += penalty;
					tmpscore += dis[ms1][ms2];   /* sic: counted twice */
					while( ( ms1 = (unsigned char)mseq1[++k] ) == '-' )
						tmpscore += dis[ms1][ms2];
					k--;
					if( k > len2 ) break;
					continue;
				}
				if( ms2 == '-' )
				{
					tmpscore += penalty;
					tmpscore += dis[ms1][ms2];
					while( ( ms2 = (unsigned char)mseq2[++k] ) == '-' )
						tmpscore += dis[ms1][ms2];
					k--;
					if( k > len2 ) break;
					continue;
				}
			}
			value += tmpscore * efficient;
		}
	}
	return value;
}
