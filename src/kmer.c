/* kmer: k-mer based distances between unaligned sequences.
 *
 * Port of the 6-mer distance calculation in MAFFT's disttbfast.c
 * (seq_grp, makepointtable, makecompositiontable_p, commonsextet_p).
 * Residues are first reduced to a 6-letter (protein) or 4-letter
 * (nucleotide) alphabet; the distance is derived from the number of shared
 * 6-tuples, normalised by sequence lengths.
 *
 * Derived from MAFFT (Copyright (c) 2009 Kazutaka Katoh, BSD license).
 */
#include "kmer.h"
#include "parallel.h"
#include "halfmtx.h"

#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#define END_OF_VEC -1

#define PLENFACA 0.01
#define PLENFACB 10000
#define PLENFACC 10000
#define PLENFACD 0.1
#define D6LENFACA 0.01
#define D6LENFACB 2500
#define D6LENFACC 2500
#define D6LENFACD 0.1

static void *xcalloc( size_t n, size_t sz )
{
	void *p = calloc( n ? n : 1, sz );
	if( !p ) { fprintf( stderr, "cmafft: out of memory\n" ); exit( 1 ); }
	return p;
}

/* Residues -> reduced alphabet codes, terminated by END_OF_VEC.  A sequence
 * shorter than one tuple gets code -1 at its start (no tuples). */
static void seq_grp( const scoring *sc, int *grp, const char *seq, int *nunknown )
{
	int *grpbk = grp;
	if( sc->seqtype == 'd' )
	{
		while( *seq )
		{
			int tmp = sc->amino_grp[(unsigned char)*seq++];
			if( tmp < 4 ) *grp++ = tmp;
			else ( *nunknown )++;
		}
	}
	else
	{
		while( *seq )
		{
			int tmp = sc->amino_grp[(unsigned char)*seq++];
			if( tmp < 6 ) *grp++ = tmp;
			else ( *nunknown )++;
		}
	}
	*grp = END_OF_VEC;
	if( grp - grpbk < 6 ) *grpbk = -1;
}

/* Codes -> rolling 6-tuple indices (base 4 or 6). */
static void makepointtable( int *pointt, const int *n, int base )
{
	int point, b5 = base*base*base*base*base;
	const int *p;

	if( *n == -1 )
	{
		*pointt = -1;
		return;
	}
	p = n;
	point  = *n++ * b5;
	point += *n++ * base*base*base*base;
	point += *n++ * base*base*base;
	point += *n++ * base*base;
	point += *n++ * base;
	point += *n++;
	*pointt++ = point;
	while( *n != END_OF_VEC )
	{
		point -= *p++ * b5;
		point *= base;
		point += *n++;
		*pointt++ = point;
	}
	*pointt = END_OF_VEC;
}

/* Number of tuples of pointt that also occur in the composition table,
 * counting multiplicities up to the table's count. memo/ct are scratch. */
static int common_tuples( const int *table, const int *pointt, int *memo, int *ct )
{
	int value = 0, point, *cp;
	unsigned int tmp;

	if( *pointt == -1 ) return 0;
	cp = ct;
	while( ( point = *pointt++ ) != END_OF_VEC )
	{
		tmp = memo[point]++;
		if( tmp < (unsigned int)table[point] ) value++;
		if( tmp == 0 ) *cp++ = point;
	}
	*cp = END_OF_VEC;
	cp = ct;
	while( *cp != END_OF_VEC ) memo[*cp++] = 0;
	return value;
}

/* one row of shared-tuple counts: mtx[i][j-i] for j >= i */
typedef struct {
	int nseq, tsize, nthreads;
	int **pointt, **memo, **ct, **table;
	double **mtx;
} kmer_rows;

static void kmer_row( void *ctx, int tid, int i )
{
	kmer_rows *r = ctx;
	int j, *table = r->table[tid];
	const int *p;
	if( i % 100 == 0 ) fprintf( stderr, "\r% 5d / %d", i+1, r->nseq );
	for( p=r->pointt[i]; *p != END_OF_VEC; p++ ) table[*p]++;
	for( j=i; j<r->nseq; j++ )
		r->mtx[i][j-i] = (double)common_tuples( table, r->pointt[j], r->memo[tid], r->ct[tid] );
	for( p=r->pointt[i]; *p != END_OF_VEC; p++ ) table[*p] = 0;
}

double **kmer_distance_matrix( const scoring *sc, int nseq, char **seq, int *nunknown, int nthreads )
{
	int i, j, maxl, tsize, *nogaplen, **pointt, *grpseq;
	int nlenmax = 0;
	double lenfaca, lenfacb, lenfacc, lenfacd;
	double **mtx;
	char *tmpseq;

	for( i=0; i<nseq; i++ )
	{
		int l = (int)strlen( seq[i] );
		if( l > nlenmax ) nlenmax = l;
	}
	if( sc->seqtype == 'd' )
	{
		tsize = 4*4*4*4*4*4;
		lenfaca = D6LENFACA; lenfacb = D6LENFACB; lenfacc = D6LENFACC; lenfacd = D6LENFACD;
	}
	else
	{
		tsize = 6*6*6*6*6*6;
		lenfaca = PLENFACA; lenfacb = PLENFACB; lenfacc = PLENFACC; lenfacd = PLENFACD;
	}

	tmpseq = xcalloc( nlenmax + 1, 1 );
	grpseq = xcalloc( nlenmax + 1, sizeof( int ) );
	nogaplen = xcalloc( nseq, sizeof( int ) );
	pointt = xcalloc( nseq, sizeof( int * ) );
	*nunknown = 0;
	maxl = 0;
	for( i=0; i<nseq; i++ )
	{
		const char *s;
		char *t = tmpseq;
		for( s=seq[i]; *s; s++ ) if( *s != '-' ) *t++ = *s;
		*t = 0;
		nogaplen[i] = (int)( t - tmpseq );
		if( nogaplen[i] > maxl ) maxl = nogaplen[i];
		pointt[i] = xcalloc( nlenmax + 1, sizeof( int ) );
		seq_grp( sc, grpseq, tmpseq, nunknown );
		makepointtable( pointt[i], grpseq, sc->seqtype == 'd' ? 4 : 6 );
	}

	mtx = halfmtx_alloc( nseq );
	{
		kmer_rows r;
		int t;
		r.nseq = nseq;
		r.tsize = tsize;
		r.pointt = pointt;
		r.mtx = mtx;
		r.nthreads = par_nthreads( nthreads );
		r.memo = xcalloc( r.nthreads, sizeof( int * ) );
		r.ct = xcalloc( r.nthreads, sizeof( int * ) );
		r.table = xcalloc( r.nthreads, sizeof( int * ) );
		for( t=0; t<r.nthreads; t++ )
		{
			r.memo[t] = xcalloc( tsize, sizeof( int ) );
			r.ct[t] = xcalloc( ( maxl < tsize ? maxl : tsize ) + 1, sizeof( int ) );
			r.table[t] = xcalloc( tsize, sizeof( int ) );
		}
		par_for( r.nthreads, nseq, kmer_row, &r );
		for( t=0; t<r.nthreads; t++ ) { free( r.memo[t] ); free( r.ct[t] ); free( r.table[t] ); }
		free( r.memo ); free( r.ct ); free( r.table );
	}
	fprintf( stderr, "\ndone.\n\n" );

	for( i=0; i<nseq-1; i++ )
	{
		for( j=i+1; j<nseq; j++ )
		{
			double longer, shorter, lenfac, bunbo;
			if( nogaplen[i] > nogaplen[j] )
			{
				longer = (double)nogaplen[i];
				shorter = (double)nogaplen[j];
			}
			else
			{
				longer = (double)nogaplen[j];
				shorter = (double)nogaplen[i];
			}
			lenfac = 1.0 / ( shorter / longer * lenfacd + lenfacb / ( longer + lenfacc ) + lenfaca );
			bunbo = mtx[i][0] < mtx[j][0] ? mtx[i][0] : mtx[j][0];
			if( bunbo == 0.0 )
				mtx[i][j-i] = 2.0;
			else
				mtx[i][j-i] = ( 1.0 - mtx[i][j-i] / bunbo ) * lenfac * 2.0;
		}
	}

	for( i=0; i<nseq; i++ ) free( pointt[i] );
	free( pointt );
	free( nogaplen );
	free( grpseq );
	free( tmpseq );
	return mtx;
}
