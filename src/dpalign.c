/* dpalign: dynamic-programming aligners (see dpalign.h).
 *
 * dp_align11 is a port of G__align11 and its Atracking (Galign11.c).
 * Loop structure and floating point operation order are kept exactly.
 *
 * Derived from MAFFT (Copyright (c) 2009 Kazutaka Katoh, BSD license).
 */
#include "dpalign.h"

#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#define TERMGAPFAC 0.0
#define TERMGAPFAC_EX 0.0
#define MAXRESULTLEN 5000000   /* upstream's N */

struct dp_workspace {
	/* pairwise (dp_align11) buffers, sized for lengths up to len1 x len2 */
	int len1, len2;
	double *w1, *w2, *match, *initverticalw, *lastverticalw, *m;
	int *mp;
	char *mseq1, *mseq2;
	int **ijp;          /* traceback, (len1+10) x (len2+10) */
	int ijp1, ijp2;
	double (*amino_dyn)[256];   /* letter-indexed copy of the dynamic matrix */
};

static void *xmalloc( size_t n )
{
	void *p = malloc( n ? n : 1 );
	if( !p ) { fprintf( stderr, "cmafft: out of memory\n" ); exit( 1 ); }
	return p;
}

static void *xcalloc( size_t n, size_t sz )
{
	void *p = calloc( n ? n : 1, sz );
	if( !p ) { fprintf( stderr, "cmafft: out of memory\n" ); exit( 1 ); }
	return p;
}

dp_workspace *dp_workspace_new( void )
{
	dp_workspace *ws = xcalloc( 1, sizeof *ws );
	ws->amino_dyn = xcalloc( 256, sizeof *ws->amino_dyn );
	return ws;
}

static void free_ijp( dp_workspace *ws )
{
	int i;
	if( !ws->ijp ) return;
	for( i=0; i<ws->ijp1; i++ ) free( ws->ijp[i] );
	free( ws->ijp );
	ws->ijp = NULL;
	ws->ijp1 = ws->ijp2 = 0;
}

static void free_pair( dp_workspace *ws )
{
	free( ws->w1 ); free( ws->w2 ); free( ws->match );
	free( ws->initverticalw ); free( ws->lastverticalw );
	free( ws->m ); free( ws->mp );
	free( ws->mseq1 ); free( ws->mseq2 );
	ws->w1 = ws->w2 = ws->match = ws->initverticalw = ws->lastverticalw = ws->m = NULL;
	ws->mp = NULL;
	ws->mseq1 = ws->mseq2 = NULL;
	ws->len1 = ws->len2 = 0;
}

void dp_workspace_free( dp_workspace *ws )
{
	if( !ws ) return;
	free_pair( ws );
	free_ijp( ws );
	free( ws->amino_dyn );
	free( ws );
}

/* traceback matrix of at least n1 x n2 */
static int **get_ijp( dp_workspace *ws, int n1, int n2 )
{
	int i;
	if( n1 > ws->ijp1 || n2 > ws->ijp2 )
	{
		int a = n1 > ws->ijp1 ? n1 : ws->ijp1;
		int b = n2 > ws->ijp2 ? n2 : ws->ijp2;
		free_ijp( ws );
		ws->ijp = xcalloc( a, sizeof( int * ) );
		for( i=0; i<a; i++ ) ws->ijp[i] = xcalloc( b, sizeof( int ) );
		ws->ijp1 = a;
		ws->ijp2 = b;
	}
	return ws->ijp;
}

static void match_calc_mtx( double (*mtx)[256], double *match, const char *s1, const char *seq2, int i1, int lgth2 )
{
	const double *row = mtx[(unsigned char)s1[i1]];
	while( lgth2-- ) *match++ = row[(unsigned char)*seq2++];
}

/* Traceback (Atracking in Galign11.c).  Writes the aligned strings into
 * ws->mseq1/mseq2 and returns the start pointers through r1/r2. */
static double traceback11( const scoring *sc, double *lasthorizontalw, double *lastverticalw,
                           const char *seq1, const char *seq2, char *mseq1, char *mseq2, char **r1, char **r2,
                           int **ijp, int tailgp, const int *warpis, const int *warpjs, int warpbase, char gap )
{
	int i, j, l, ifi, jfi, k, limk;
	int lgth1 = (int)strlen( seq1 ), lgth2 = (int)strlen( seq2 ), iin, jin;
	double wm = 0.0, g;
	double fpenalty = (double)sc->penalty;
	double fpenalty_ex = (double)sc->penalty_ex;

	for( i=0; i<lgth1+1; i++ ) ijp[i][0] = i + 1;
	for( j=0; j<lgth2+1; j++ ) ijp[0][j] = -( j + 1 );

	if( tailgp != 1 )
	{
		wm = lasthorizontalw[lgth2-1] - 1.0;
		for( j=lgth2-2; j>=0; j-- )
		{
			if( ( g = lasthorizontalw[j] + ( fpenalty * TERMGAPFAC + fpenalty_ex * ( lgth2-1-j ) * TERMGAPFAC_EX ) ) > wm )
			{
				wm = g;
				ijp[lgth1][lgth2] = -( lgth2 - j );
			}
		}
		for( i=lgth1-2; i>=0; i-- )
		{
			if( ( g = lastverticalw[i] + ( fpenalty * TERMGAPFAC + fpenalty_ex * ( lgth1-1-i ) * TERMGAPFAC_EX ) ) > wm )
			{
				wm = g;
				ijp[lgth1][lgth2] = +( lgth1 - i );
			}
		}
		if( lasthorizontalw[lgth2-1] > wm )
		{
			wm = lasthorizontalw[lgth2-1];
			ijp[lgth1][lgth2] = 0;
		}
	}

	mseq1 += lgth1 + lgth2;
	*mseq1 = 0;
	mseq2 += lgth1 + lgth2;
	*mseq2 = 0;

	iin = lgth1; jin = lgth2;
	limk = lgth1 + lgth2 + 1;
	for( k=0; k<limk; k++ )
	{
		if( ijp[iin][jin] >= warpbase )
		{
			ifi = warpis[ijp[iin][jin]-warpbase];
			jfi = warpjs[ijp[iin][jin]-warpbase];
		}
		else if( ijp[iin][jin] < 0 )
		{
			ifi = iin-1; jfi = jin+ijp[iin][jin];
		}
		else if( ijp[iin][jin] > 0 )
		{
			ifi = iin-ijp[iin][jin]; jfi = jin-1;
		}
		else
		{
			ifi = iin-1; jfi = jin-1;
		}

		if( ifi == -warpbase && jfi == -warpbase )
		{
			l = iin;
			while( --l >= 0 )
			{
				*--mseq1 = seq1[l];
				*--mseq2 = gap;
				k++;
			}
			l = jin;
			while( --l >= 0 )
			{
				*--mseq1 = gap;
				*--mseq2 = seq2[l];
				k++;
			}
			break;
		}
		else
		{
			l = iin - ifi;
			while( --l > 0 )
			{
				*--mseq1 = seq1[ifi+l];
				*--mseq2 = gap;
				k++;
			}
			l = jin - jfi;
			while( --l > 0 )
			{
				*--mseq1 = gap;
				*--mseq2 = seq2[jfi+l];
				k++;
			}
		}
		if( iin <= 0 || jin <= 0 ) break;
		*--mseq1 = seq1[ifi];
		*--mseq2 = seq2[jfi];
		k++;
		iin = ifi; jin = jfi;
	}
	*r1 = mseq1;
	*r2 = mseq2;
	return wm;
}

double dp_align11( dp_workspace *ws, const scoring *sc, double dyn[26][26],
                   char *seq1, char *seq2, int alloclen, int headgp, int tailgp, char gapchar )
{
	int i, j, lasti, lastj, lgth1, lgth2, resultlen, warpbase, warpn = 0;
	double wm, wmo, g, mi, *currentw, *previousw, *wtmp;
	double fpenalty = (double)sc->penalty;
	double fpenalty_shift = (double)sc->penalty_shift;
	double fpenalty_ex = (double)sc->penalty_ex;
	double fpenalty_tmp, fpenalty_ex_i;
	double *m, *mjpt, *prept, *curpt;
	int *mp, *mpjpt, *ijppt, mpi, **ijp;
	int *warpis = NULL, *warpjs = NULL;
	int *warpi = NULL, *warpj = NULL, *prevwarpi = NULL, *prevwarpj = NULL;
	double *wmrecords = NULL, *prevwmrecords = NULL;
	double curm = 0.0, *wmrecordspt = NULL, *wmrecords1pt = NULL, *prevwmrecordspt = NULL;
	int *warpipt = NULL, *warpjpt = NULL;
	char *r1, *r2;

	lgth1 = (int)strlen( seq1 );
	lgth2 = (int)strlen( seq2 );
	warpbase = lgth1 + lgth2;

	if( sc->trywarp )
	{
		if( headgp == 0 || tailgp == 0 )
		{
			fprintf( stderr, "At present, headgp and tailgp must be 1 to allow shift.\n" );
			exit( 1 );
		}
		wmrecords = xcalloc( lgth2+1, sizeof( double ) );
		warpi = xcalloc( lgth2+1, sizeof( int ) );
		warpj = xcalloc( lgth2+1, sizeof( int ) );
		prevwmrecords = xcalloc( lgth2+1, sizeof( double ) );
		prevwarpi = xcalloc( lgth2+1, sizeof( int ) );
		prevwarpj = xcalloc( lgth2+1, sizeof( int ) );
		for( i=0; i<lgth2+1; i++ ) prevwarpi[i] = -warpbase;
		for( i=0; i<lgth2+1; i++ ) prevwarpj[i] = -warpbase;
		for( i=0; i<lgth2+1; i++ ) warpi[i] = -warpbase;
		for( i=0; i<lgth2+1; i++ ) warpj[i] = -warpbase;
	}

	if( lgth1 == 0 && lgth2 == 0 ) return 0.0;
	if( lgth1 == 0 )
	{
		seq1[lgth2] = 0;
		while( lgth2 ) seq1[--lgth2] = gapchar;
		return 0.0;
	}
	if( lgth2 == 0 )
	{
		seq2[lgth1] = 0;
		while( lgth1 ) seq2[--lgth1] = gapchar;
		return 0.0;
	}

	wm = 0.0;
	if( lgth1 > ws->len1 || lgth2 > ws->len2 )
	{
		int ll1 = (int)( 1.3*lgth1 ) > ws->len1 ? (int)( 1.3*lgth1 ) : ws->len1;
		int ll2 = (int)( 1.3*lgth2 ) > ws->len2 ? (int)( 1.3*lgth2 ) : ws->len2;
		free_pair( ws );
		ll1 += 100;
		ll2 += 100;
		ws->w1 = xcalloc( ll2+2, sizeof( double ) );
		ws->w2 = xcalloc( ll2+2, sizeof( double ) );
		ws->match = xcalloc( ll2+2, sizeof( double ) );
		ws->initverticalw = xcalloc( ll1+2, sizeof( double ) );
		ws->lastverticalw = xcalloc( ll1+2, sizeof( double ) );
		ws->m = xcalloc( ll2+2, sizeof( double ) );
		ws->mp = xcalloc( ll2+2, sizeof( int ) );
		ws->mseq1 = xmalloc( ll1+ll2+1 );
		ws->mseq2 = xmalloc( ll1+ll2+1 );
		ws->len1 = ll1 - 100;
		ws->len2 = ll2 - 100;
	}
	for( i=0; i<sc->nalphabets; i++ ) for( j=0; j<sc->nalphabets; j++ )
		ws->amino_dyn[sc->amino[i]][sc->amino[j]] = dyn[i][j];

	ijp = get_ijp( ws, ws->len1 + 10, ws->len2 + 10 );
	m = ws->m;
	mp = ws->mp;
	currentw = ws->w1;
	previousw = ws->w2;

	match_calc_mtx( ws->amino_dyn, ws->initverticalw, seq2, seq1, 0, lgth1 );
	match_calc_mtx( ws->amino_dyn, currentw, seq1, seq2, 0, lgth2 );

	if( headgp == 1 )
	{
		for( i=1; i<lgth1+1; i++ ) ws->initverticalw[i] += fpenalty;
		for( j=1; j<lgth2+1; j++ ) currentw[j] += fpenalty;
	}
	else
	{
		for( i=1; i<lgth1+1; i++ )
		{
			ws->initverticalw[i] += fpenalty * TERMGAPFAC;
			ws->initverticalw[i] += fpenalty_ex * i * TERMGAPFAC_EX;
		}
		for( j=1; j<lgth2+1; j++ )
		{
			currentw[j] += fpenalty * TERMGAPFAC;
			currentw[j] += fpenalty_ex * j * TERMGAPFAC_EX;
		}
	}

	for( j=1; j<lgth2+1; ++j )
	{
		m[j] = currentw[j-1]; mp[j] = 0;
	}
	ws->lastverticalw[0] = currentw[lgth2-1];

	if( tailgp ) lasti = lgth1+1; else lasti = lgth1;
	lastj = lgth2+1;

	for( i=1; i<lasti; i++ )
	{
		wtmp = previousw;
		previousw = currentw;
		currentw = wtmp;

		previousw[0] = ws->initverticalw[i-1];
		match_calc_mtx( ws->amino_dyn, currentw, seq1, seq2, i, lgth2 );
		currentw[0] = ws->initverticalw[i];

		mi = previousw[0]; mpi = 0;
		ijppt = ijp[i] + 1;
		mjpt = m + 1;
		prept = previousw;
		curpt = currentw + 1;
		mpjpt = mp + 1;
		if( sc->trywarp )
		{
			prevwmrecordspt = prevwmrecords;
			wmrecordspt = wmrecords+1;
			wmrecords1pt = wmrecords;
			warpipt = warpi + 1;
			warpjpt = warpj + 1;
		}

		if( i < lgth1 ) fpenalty_ex_i = fpenalty_ex;
		else fpenalty_ex_i = 0.0;

		for( j=1; j<lastj; j++ )
		{
			wm = *prept;
			*ijppt = 0;

			if( ( g = mi+fpenalty ) > wm )
			{
				wm = g;
				*ijppt = -( j - mpi );
			}
			if( ( g = *prept ) >= mi )
			{
				mi = g;
				mpi = j-1;
			}
			mi += fpenalty_ex_i;

			if( ( g = *mjpt + fpenalty ) > wm )
			{
				wm = g;
				*ijppt = +( i - *mpjpt );
			}
			if( ( g = *prept ) >= *mjpt )
			{
				*mjpt = g;
				*mpjpt = i-1;
			}
			if( j < lgth2 ) m[j] += fpenalty_ex;

			if( sc->trywarp )
			{
				fpenalty_tmp = fpenalty_shift + fpenalty_ex * ( i - prevwarpi[j-1] + j - prevwarpj[j-1] );
				if( ( g = *prevwmrecordspt++ + fpenalty_tmp ) > wm )
				{
					if( warpn && prevwarpi[j-1] == warpis[warpn-1] && prevwarpj[j-1] == warpjs[warpn-1] )
					{
						*ijppt = warpbase + warpn - 1;
					}
					else
					{
						*ijppt = warpbase + warpn;
						warpis = realloc( warpis, sizeof( int ) * ( warpn+1 ) );
						warpjs = realloc( warpjs, sizeof( int ) * ( warpn+1 ) );
						if( !warpis || !warpjs ) { fprintf( stderr, "cmafft: out of memory\n" ); exit( 1 ); }
						warpis[warpn] = prevwarpi[j-1];
						warpjs[warpn] = prevwarpj[j-1];
						warpn++;
					}
					wm = g;
				}
				curm = *curpt + wm;
				if( *wmrecords1pt > *wmrecordspt )
				{
					*wmrecordspt = *wmrecords1pt;
					*warpipt = *( warpipt-1 );
					*warpjpt = *( warpjpt-1 );
				}
				if( curm > *wmrecordspt )
				{
					*wmrecordspt = curm;
					*warpipt = i;
					*warpjpt = j;
				}
				wmrecordspt++;
				wmrecords1pt++;
				warpipt++;
				warpjpt++;
			}

			*curpt++ += wm;
			ijppt++;
			mjpt++;
			prept++;
			mpjpt++;
		}
		ws->lastverticalw[i] = currentw[lgth2-1];

		if( sc->trywarp )
		{
			memcpy( prevwmrecords, wmrecords, lastj * sizeof( double ) );
			memcpy( prevwarpi, warpi, lastj * sizeof( int ) );
			memcpy( prevwarpj, warpj, lastj * sizeof( int ) );
		}
	}

	if( sc->trywarp )
	{
		free( wmrecords );
		free( prevwmrecords );
		free( warpi );
		free( warpj );
		free( prevwarpi );
		free( prevwarpj );
	}

	wmo = traceback11( sc, currentw, ws->lastverticalw, seq1, seq2, ws->mseq1, ws->mseq2, &r1, &r2,
	                   ijp, tailgp, warpis, warpjs, warpbase, gapchar );
	if( !tailgp ) wm = wmo;
	free( warpis );
	free( warpjs );

	resultlen = (int)strlen( r1 );
	if( alloclen < resultlen || resultlen > MAXRESULTLEN )
	{
		fprintf( stderr, "alloclen=%d, resultlen=%d, N=%d\n", alloclen, resultlen, MAXRESULTLEN );
		fprintf( stderr, "LENGTH OVER!\n" );
		exit( 1 );
	}
	strcpy( seq1, r1 );
	strcpy( seq2, r2 );
	return wm;
}
