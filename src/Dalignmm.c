#include "mltaln.h"
#include "dp.h"

#define DEBUG 0

#define WMCHECK 1
#define ALGZSTRAIGHT 0
#define ALGZGAP 0
#define USEGAPLENMTX 0
#define USEGAPLENHALF 0
#define FREEFREQUENTLY 1

#define IDATEND 0


#define MACHIGAI 0
#define OUTGAP0TRY 0
#define XXXXXXX    0
#define USE_PENALTY_EX  0
#define FASTMATCHCALC 1
#define SLOW 0

#define zero 0
#define one 1



static int PFACERROR = 0;


static TLS double **impmtx = NULL;
static TLS int impalloclen = 0;

double imp_match_out_scD( int i1, int j1 )
{
//	fprintf( stderr, "imp+match = %f\n", impmtx[i1][j1] * fastathreshold );
//	fprintf( stderr, "val = %f\n", impmtx[i1][j1] );
	return( impmtx[i1][j1] );
}

typedef struct _gaplenvec
{
	int relend;
	int idatnext;
	int idatprev;
	int npat;
	int len; // sukoshi muda.
	double freq;
} Gaplen;


static void imp_match_out_vead( double *imp, int i1, int lgth2 )
{
	double *pt = impmtx[i1];
	while( lgth2-- )
		*imp++ += *pt++;
}
static void imp_match_out_vead_tate( double *imp, int j1, int lgth1 )
{
	int i;
	for( i=0; i<lgth1; i++ )
		*imp++ += impmtx[i][j1];
}



void imp_match_init_strictD( double *imp, int clus1, int clus2, int lgth1, int lgth2, char **seq1, char **seq2, double *eff1, double *eff2, double *eff1_kozo, double *eff2_kozo, LocalHom ***localhom, char *swaplist, int forscore, int *orinum1, int *orinum2, int *uselh, int *seedinlh1, int *seedinlh2, int nodeid, int nfiles )
{
//	int i, j, k1, k2, tmpint, start1, start2, end1, end2;
//	double effij;
//	double effij_kozo;
//	double effijx;
//	char *pt, *pt1, *pt2;
//	static TLS char *nocount1 = NULL;
//	static TLS char *nocount2 = NULL;
//	LocalHom *tmpptr;

	if( seq1 == NULL )
	{
		if( impmtx ) FreeFloatMtx( impmtx );
		impmtx = NULL;
//		if( nocount1 ) free( nocount1 );
//		nocount1 = NULL;
//		if( nocount2 ) free( nocount2 );
//		nocount2 = NULL;
		
		return;
	}

	if( impalloclen < lgth1 + 2 || impalloclen < lgth2 + 2 )
	{
		if( impmtx ) FreeFloatMtx( impmtx );
//		if( nocount1 ) free( nocount1 );
//		if( nocount2 ) free( nocount2 );
		impalloclen = MAX( lgth1, lgth2 ) + 2;
		impmtx = AllocateFloatMtx( impalloclen, impalloclen );
//		nocount1 = AllocateCharVec( impalloclen );
//		nocount2 = AllocateCharVec( impalloclen );
	}

	if( nodeid == -1 )
		fillimp( impmtx, imp, clus1, clus2, lgth1, lgth2, seq1, seq2, eff1, eff2, eff1_kozo, eff2_kozo, localhom, swaplist, forscore, orinum1, orinum2 );
	else
		fillimp_file( impmtx, imp, clus1, clus2, lgth1, lgth2, seq1, seq2, eff1, eff2, eff1_kozo, eff2_kozo, localhom, swaplist, forscore, orinum1, orinum2, uselh, seedinlh1, seedinlh2, nodeid, nfiles );
}





static void match_calc_del( int **which, double ***matrices, double *match, int n1, char **seq1, double *eff1, int n2, char **seq2, double *eff2, int i1, int lgth2, int mid, int nmask, int *mask1, int *mask2 ) 
{
// osoi!
	int i, j, k, m;
	int c1, c2;
//	fprintf( stderr, "\nmatch_calc_dynamicmtx... %d", i1 );
//	fprintf( stderr, "\nseq1[0]=%s\n", seq1[0] );
//	fprintf( stderr, "\nseq2[0]=%s\n", seq2[0] );
//	for( i=0; i<n1; i++ ) for( j=0; j<n2; j++ )
//	{
//		if( flip ) reporterr( "in match_calc_slow, which[%d][%d] = %d\n", j, i, which[j][i] );
//		else       reporterr( "in match_calc_slow, which[%d][%d] = %d\n", i, j, which[i][j] );
//	}
	for( k=0; k<lgth2; k++ )
	{
		for( m=0; m<nmask; m++ )
		{
			i = mask1[m];
			j = mask2[m];
//			reporterr( "Deleting %d-%d (c=%d)\n", i, j, mid );
//			if( k==0 ) fprintf( stderr, "pairoffset[%d][%d] = %f\n", i, j, po );
			c1 = amino_n[(unsigned char)seq1[i][i1]];
			c2 = amino_n[(unsigned char)seq2[j][k]];
//			reporterr( "k=%d, c1=%d, c2=%d, seq1[i][i1]=%c, seq2[%d][%d]=%c\n", k, c1, c2, seq1[i][i1], j, k, seq2[j][k] );
			if( seq1[i][i1] == '-' || seq2[j][k] == '-' ) continue;
			if( c1 < 0 || c2 < 0 ) continue;
//			fprintf( stderr, "c1=%d, c2=%d\n", c1, c2 );
//			fprintf( stderr, "match[k] = %f -> ", match[k], mid );
			match[k] -= matrices[mid][c1][c2] * eff1[i] * eff2[j];
//			fprintf( stderr, "match[k] = %f (mid=%d)\n", match[k], mid );
		}
	}
//	fprintf( stderr, "done\n" );
	return;
}


static void fillzero( double *s, int l )
{
	while( l-- ) *s++ = 0.0;
}


static void match_calc_add( double **scoreingmtx, double *match, double **cpmx1, double **cpmx2, int i1, int lgth2, double **doublework, int **intwork, int initialize )
{
//	fprintf( stderr, "\nmatch_calc... %d", i1 );
	int j, l;
//	double scarr[26];
	double **cpmxpd = doublework;
	int **cpmxpdn = intwork;
	double *matchpt, *cpmxpdpt, **cpmxpdptpt;
	int *cpmxpdnpt, **cpmxpdnptpt;
	double *scarr;
	scarr = calloc( nalphabets, sizeof( double ) );
	if( initialize )
	{
		int count = 0;
		for( j=0; j<lgth2; j++ )
		{
			count = 0;
			for( l=0; l<nalphabets; l++ )
			{
				if( cpmx2[l][j] )
				{
					cpmxpd[j][count] = cpmx2[l][j];
					cpmxpdn[j][count] = l;
					count++;
				}
			}
			cpmxpdn[j][count] = -1;
		}
	}

	{
		for( l=0; l<nalphabets; l++ )
		{
			scarr[l] = 0.0;
			for( j=0; j<nalphabets; j++ )
//				scarr[l] += n_dis[j][l] * cpmx1[j][i1];
//				scarr[l] += n_dis_consweight_multi[j][l] * cpmx1[j][i1];
				scarr[l] += scoreingmtx[j][l] * cpmx1[j][i1];
		}
		matchpt = match;
		cpmxpdnptpt = cpmxpdn;
		cpmxpdptpt = cpmxpd;
		while( lgth2-- )
		{
//			*matchpt = 0.0;
			cpmxpdnpt = *cpmxpdnptpt++;
			cpmxpdpt = *cpmxpdptpt++;
			while( *cpmxpdnpt>-1 )
				*matchpt += scarr[*cpmxpdnpt++] * *cpmxpdpt++;
			matchpt++;
		} 
	}
	free( scarr );
//	fprintf( stderr, "done\n" );
}

static void match_calc( double **n_dynamicmtx, double *match, double **cpmx1, double **cpmx2, int i1, int lgth2, double **doublework, int **intwork, int initialize )
{
//	fprintf( stderr, "\nmatch_calc... %d", i1 );
	int j, l;
//	double scarr[26];
	double **cpmxpd = doublework;
	int **cpmxpdn = intwork;
	double *matchpt, *cpmxpdpt, **cpmxpdptpt;
	int *cpmxpdnpt, **cpmxpdnptpt;
	double *scarr;
	scarr = calloc( nalphabets, sizeof( double ) );
	if( initialize )
	{
		int count = 0;
		for( j=0; j<lgth2; j++ )
		{
			count = 0;
			for( l=0; l<nalphabets; l++ )
			{
				if( cpmx2[l][j] )
				{
					cpmxpd[j][count] = cpmx2[l][j];
					cpmxpdn[j][count] = l;
					count++;
				}
			}
			cpmxpdn[j][count] = -1;
		}
	}

	{
		for( l=0; l<nalphabets; l++ )
		{
			scarr[l] = 0.0;
			for( j=0; j<nalphabets; j++ )
//				scarr[l] += n_dis[j][l] * cpmx1[j][i1];
//				scarr[l] += n_dis_consweight_multi[j][l] * cpmx1[j][i1];
				scarr[l] += n_dynamicmtx[j][l] * cpmx1[j][i1];
		}
		matchpt = match;
		cpmxpdnptpt = cpmxpdn;
		cpmxpdptpt = cpmxpd;
		while( lgth2-- )
		{
			*matchpt = 0.0;
			cpmxpdnpt = *cpmxpdnptpt++;
			cpmxpdpt = *cpmxpdptpt++;
			while( *cpmxpdnpt>-1 )
				*matchpt += scarr[*cpmxpdnpt++] * *cpmxpdpt++;
			matchpt++;
		} 
	}
	free( scarr );
//	fprintf( stderr, "done\n" );
}

static void Atracking_localhom( double *impwmpt, double *lasthorizontalw, double *lastverticalw, 
						char **seq1, char **seq2, 
                        char **mseq1, char **mseq2, 
                        int **ijp, int icyc, int jcyc,
						int *warpis, int *warpjs, int warpbase )
{
	int i, j, l, iin, jin, ifi, jfi, lgth1, lgth2, k, limk;
	double wm;
	char *gaptable1, *gt1bk;
	char *gaptable2, *gt2bk;
	lgth1 = strlen( seq1[0] );
	lgth2 = strlen( seq2[0] );
	gt1bk = AllocateCharVec( lgth1+lgth2+1 );
	gt2bk = AllocateCharVec( lgth1+lgth2+1 );

 
	if( outgap == 1 )
		;
	else
	{
		wm = lastverticalw[0];
		for( i=0; i<lgth1; i++ )
		{
			if( lastverticalw[i] >= wm )
			{
				wm = lastverticalw[i];
				iin = i; jin = lgth2-1;
				ijp[lgth1][lgth2] = +( lgth1 - i );
			}
		}
		for( j=0; j<lgth2; j++ )
		{
			if( lasthorizontalw[j] >= wm )
			{
				wm = lasthorizontalw[j];
				iin = lgth1-1; jin = j;
				ijp[lgth1][lgth2] = -( lgth2 - j );
			}
		}
	}

    for( i=0; i<lgth1+1; i++ ) 
    {
        ijp[i][0] = i + 1;
    }
    for( j=0; j<lgth2+1; j++ ) 
    {
        ijp[0][j] = -( j + 1 );
    }

	gaptable1 = gt1bk + lgth1+lgth2;
	*gaptable1 = 0;
	gaptable2 = gt2bk + lgth1+lgth2;
	*gaptable2 = 0;

	iin = lgth1; jin = lgth2;
	limk = lgth1+lgth2 + 1;
	*impwmpt = 0.0;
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
				*--gaptable1 = 'o';
				*--gaptable2 = '-';
				k++;
			}
			l= jin;
			while( --l >= 0 )
			{
				*--gaptable1 = '-';
				*--gaptable2 = 'o';
			}
			break;
		}
		else
		{
			l = iin - ifi;
			while( --l ) 
			{
				*--gaptable1 = 'o';
				*--gaptable2 = '-';
				k++;
			}
			l= jin - jfi;
			while( --l )
			{
				*--gaptable1 = '-';
				*--gaptable2 = 'o';
				k++;
			}
		}
		if( iin == lgth1 || jin == lgth2 )
			;
		else
		{
			*impwmpt += (double)imp_match_out_scD( iin, jin );

//		fprintf( stderr, "impwm = %f (iin=%d, jin=%d) seq1=%c, seq2=%c\n", *impwmpt, iin, jin, seq1[0][iin], seq2[0][jin] );
		}
		if( iin <= 0 || jin <= 0 ) break;
		*--gaptable1 = 'o';
		*--gaptable2 = 'o';
		k++;
		iin = ifi; jin = jfi;
	}

	for( i=0; i<icyc; i++ ) gapireru( mseq1[i], seq1[i], gaptable1 );
	for( j=0; j<jcyc; j++ ) gapireru( mseq2[j], seq2[j], gaptable2 );

	free( gt1bk );
	free( gt2bk );
}

static double Atracking( double *lasthorizontalw, double *lastverticalw, 
						char **seq1, char **seq2, 
                        char **mseq1, char **mseq2, 
                        int **ijp, int icyc, int jcyc,
						int tailgp,
						int *warpis, int *warpjs, int warpbase )
{
	int i, j, l, iin, jin, ifi, jfi, lgth1, lgth2, k, limk;
	double wm;
	char *gaptable1, *gt1bk;
	char *gaptable2, *gt2bk;
	lgth1 = strlen( seq1[0] );
	lgth2 = strlen( seq2[0] );

	gt1bk = AllocateCharVec( lgth1+lgth2+1 );
	gt2bk = AllocateCharVec( lgth1+lgth2+1 );

 
	if( tailgp == 1 )
		;
	else
	{
		wm = lastverticalw[0];
		for( i=0; i<lgth1; i++ )
		{
			if( lastverticalw[i] >= wm )
			{
				wm = lastverticalw[i];
				iin = i; jin = lgth2-1;
				ijp[lgth1][lgth2] = +( lgth1 - i );
			}
		}
		for( j=0; j<lgth2; j++ )
		{
			if( lasthorizontalw[j] >= wm )
			{
				wm = lasthorizontalw[j];
				iin = lgth1-1; jin = j;
				ijp[lgth1][lgth2] = -( lgth2 - j );
			}
		}
	}

    for( i=0; i<lgth1+1; i++ ) 
    {
        ijp[i][0] = i + 1;
    }
    for( j=0; j<lgth2+1; j++ ) 
    {
        ijp[0][j] = -( j + 1 );
    }

	gaptable1 = gt1bk + lgth1+lgth2;
	*gaptable1 = 0;
	gaptable2 = gt2bk + lgth1+lgth2;
	*gaptable2 = 0;

	iin = lgth1; jin = lgth2;
	limk = lgth1+lgth2 + 1;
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
				*--gaptable1 = 'o';
				*--gaptable2 = '-';
				k++;
			}
			l= jin;
			while( --l >= 0 )
			{
				*--gaptable1 = '-';
				*--gaptable2 = 'o';
			}
			break;
		}
		else
		{
			l = iin - ifi;
			while( --l ) 
			{
				*--gaptable1 = 'o';
				*--gaptable2 = '-';
				k++;
			}
			l= jin - jfi;
			while( --l )
			{
				*--gaptable1 = '-';
				*--gaptable2 = 'o';
				k++;
			}
		}
		if( iin <= 0 || jin <= 0 ) break;
		*--gaptable1 = 'o';
		*--gaptable2 = 'o';
		k++;
		iin = ifi; jin = jfi;
	}

	for( i=0; i<icyc; i++ ) gapireru( mseq1[i], seq1[i], gaptable1 );
	for( j=0; j<jcyc; j++ ) gapireru( mseq2[j], seq2[j], gaptable2 );

	free( gt1bk );
	free( gt2bk );

	return( 0.0 );
}

static void cleargaplens( Gaplen ****gaplens )
{
	int i;
//	int j, k;
	Gaplen ****ptptptpt, ***ptptpt, ***ptptptmv, **ptptmv, **ptpt;
	for( i=0; i<12; i++ )
	{
		ptptptpt = gaplens+i;

		ptptptmv = *ptptptpt;
		while( *(ptptpt=ptptptmv++) )
//		for( j=0; *(ptptpt=*ptptptpt+j); j++ )
		{
			ptptmv = *ptptpt;
			while( *(ptpt=ptptmv++)!=(Gaplen *)1 )
//			for( k=0; gaplens[i][j][k]!=(Gaplen *)1; k++ )
//			for( k=0; *(ptpt=*ptptpt+k)!=(Gaplen *)1; k++ )
			{
//				if( gaplens[i][j][k] ) free( gaplens[i][j][k] );
				if( *ptpt ) free( *ptpt );
				*ptpt = NULL;
			}
//			free( gaplens[i][j] );
			free( *ptptpt );
//			gaplens[i][j] = NULL;
			*ptptpt = NULL;
		}
	}
}


static void FreeGaplenMtx( Gaplen **mtx, int inclfreq )
{
	int i;
	if( mtx == NULL ) return;

	for( i=0; ; i++ )
	{
		if( mtx[i] )
		{
			if( mtx[i] == (Gaplen *)1 ) break;


			free( mtx[i] ); mtx[i] = NULL;
		}
	}
	free( mtx );
	mtx = NULL;
}


static void FreeGaplenCub( Gaplen ***cub )
{
	int i;
	if( cub == NULL ) return;

	for( i=0; cub[i]; i++ )
	{
		FreeGaplenMtx( cub[i], 0 );
		cub[i] = NULL;
	}
	free( cub );
	cub = NULL;
}

static int strralpha( const char *s, const char *first )
{
	int v = 0;
	s--;
	while( s >= first )
	{
		if( *s-- != '-' ) return( v );
		v++;
	}
	if( s == first-1 ) return( v );
	return( -1 );
}

static void fillgaplen( Gaplen **mtx, int l )
{
	int i, j, n, k, len, pos, idatnext;
	double freq;
	for( i=0; i<=l; i++ )
	{
//		reporterr( "i=%d\n", i );
		if( mtx[i] == NULL ) continue;
		for( n=0; (len=mtx[i][n].len)!=-1; n++ )
		{
			freq = mtx[i][n].freq;
			idatnext = n;
			for( j=0; j<len; j++ )
			{
//				reporterr( "n=%d, j=%d, i=%d, len=%d\n", n, j, i, len );
				pos = i-1-j;
//				reporterr( "pos = %d\n", pos );
				if( mtx[pos] == NULL ) 
				{
					mtx[pos] = calloc( 2, sizeof( Gaplen ) );
					mtx[pos][0].len = -1;
					mtx[pos][0].idatnext = -1;
					mtx[pos][0].idatprev = -1;
					mtx[pos][0].relend = -1;
					mtx[pos][0].freq = 0.0;
					mtx[pos][0].npat = -1;
					k = 0;
				}
				else
				{
					k = mtx[pos][0].npat;
				}
				mtx[pos] = realloc( mtx[pos], sizeof( Gaplen ) * ( k + 2 ) );
//				mtx[pos][k].len = -100000; // tsukawanai!
				mtx[pos][k].len = len; // compact no toki tsukau!
				mtx[pos][k].relend = j+1;
				mtx[pos][k].freq = freq;// tsukawanai! mtx[i][n].freq;
				mtx[pos][k].idatnext = idatnext;
				mtx[pos][k].idatprev =-1;
				mtx[pos][k].npat = -1;
				mtx[pos][k+1].len = -1;
				mtx[pos][k+1].idatnext = -1;
				mtx[pos][k+1].relend = -1;
				mtx[pos][k+1].freq = 0.0;
				mtx[pos][k+1].npat = -1;
				mtx[pos][0].npat = k+1;

				mtx[pos+1][idatnext].idatprev = k; // kanarazu aru?

				idatnext = k;
			}
		}
	}
}

static int gapvariety( int n, int l, char **seq )
{
	int i, j, gl, *known, nknown, val;
	known = calloc( l+1, sizeof( int ) );
//	for( i=0; i<n; i++ ) reporterr( "seq[%d] = %s\n", i, seq[i] );

	val = 0;
	for( j=0; j<=l; j++ )
	{
		for( i=0; i<j; i++ ) known[i] = 0;
		nknown = 0;
		for( i=0; i<n; i++ )
		{
			if( seq[i][j] == '-' ) continue;

			gl = strralpha( seq[i]+j, seq[i] );
//			reporterr( "gl = %d\n", gl );
			if( gl > 0 )
			{
				if( known[gl] )
				{
					;
				}
				else
				{
					nknown++;
				}
			}
		}
		val += nknown;
	}
	free( known );

	return( val );
}


static void gaplencount( int n, int l, Gaplen **mtx, char **seq, double *eff )
{
	int i, j, k, gl, *known, nknown;
	known = calloc( l+1, sizeof( int ) );
//	for( i=0; i<n; i++ ) reporterr( "seq[%d] = %s\n", i, seq[i] );

	for( j=0; j<=l; j++ )
	{
		if( mtx[j] ) 
		{
			if( mtx[j] == (Gaplen *)1 ) break;
			for( k=0; mtx[j][k].relend==0; k++ ) 
			{
			}
			free( mtx[j] );
		}
		mtx[j] = NULL;
	}

	for( j=0; j<=l; j++ )
	{
		for( i=0; i<j; i++ ) known[i] = 0;
		nknown = 0;
		for( i=0; i<n; i++ )
		{
			if( seq[i][j] == '-' ) continue;

			gl = strralpha( seq[i]+j, seq[i] );
//			reporterr( "gl = %d\n", gl );
			if( gl > 0 )
			{
				if( known[gl] )
				{
//					reporterr( "gl=%d, Known!\n", gl );
					for( k=0; mtx[j][k].len!=-1; k++ ) if( mtx[j][k].len == gl ) break;
					if( mtx[j][k].len == -1 )
					{
						reporterr( "Unexpected error!\n" );
						exit( 1 );
					}
					mtx[j][k].freq += eff[i];
				}
				else
				{
//					reporterr( "gl=%d, First!\n", gl );
					mtx[j] = realloc( mtx[j], sizeof( Gaplen ) * (nknown+2) );
					mtx[j][nknown].len = gl;
					mtx[j][nknown].relend = 0;
					mtx[j][nknown].freq = eff[i];
					mtx[j][nknown].idatnext = -2;
					mtx[j][nknown+1].len = -1;
					mtx[j][nknown+1].idatnext = -1;
					mtx[j][nknown+1].relend = -1;
					mtx[j][nknown+1].freq = 0.0;
					mtx[j][nknown+1].npat = -1;
					known[gl]++;
					nknown++;
					mtx[j][0].npat = nknown;
				}
			}
		}
	}
	fillgaplen( mtx, l );

	free( known );
}



static int pairgapcount( char *s1, char *s2 )
{
	char **tmpseq;
	int i, len, st, k;
	int v = 0;
	
	len = strlen( s1 );
	tmpseq = calloc( sizeof( char * ), 2 );
	tmpseq[0] = malloc( sizeof( char ) * ( len + 1 ) );
	tmpseq[1] = malloc( sizeof( char ) * ( len + 1 ) );

	strcpy( tmpseq[0], s1 );
	strcpy( tmpseq[1], s2 );

	commongappick( 2, tmpseq );
	len = strlen( tmpseq[0] );


	for( k=0; k<2; k++ )
	{
		st = 0;
		for( i=0; i<len; i++ )
		{
			if( tmpseq[k][i] == '-' )
			{
				if( st == 0 )
				{
					v++;
					st = 1;
				}
			}
			else
			{
				st = 0;
			}
		}
	}
	free( tmpseq[0] );
	free( tmpseq[1] );
	free( tmpseq );

	return( v );
}

static double calcpfac_gap_noidatend( Gaplen **gaplen1, Gaplen **gaplen2, int newgaplen, int i, int j, char *seq1, char *seq2, int disp ) // seq1 to seq2 ha debug you
{
	double pfac, pfac1, pfac10, pfac2;
	int k, l, pos1, pos2;
	Gaplen *gaplen1i, *gaplen2j, *g1, *g2;
	
	gaplen2j = gaplen2[j];
	gaplen1i = gaplen1[i];

	pfac = 0.0;
	pfac1 = 0.0;
	pfac10 = 0.0;
	if( gaplen1i ) for( k=0; (g1=gaplen1i+k)->idatnext!=-1; k++ )
	{
		pos1 = g1->relend;
		if( pos1 != 0 )
		{
			pfac2 = 0.0;
			if( gaplen2j ) for( l=0; (g2=gaplen2j+l)->idatnext!=-1; l++ ) 
			{
				pos2 = g2->relend;
				if( pos2 == 0 && g2->len >g1->len - (pos1) + newgaplen ) 
				{
					pfac2 += g2->freq;
//					reporterr( "hit! pfac2=%f, .freq=%f\n", pfac2, gaplen2[j][l].freq );
				}
//				else
//					reporterr( "does not hit! pfac2=%f, gaplen1[i][k].len=%d, gaplen[i][k].relend=%d, newgaplen=%d\n", pfac2, gaplen1[i][k].len, gaplen1[i][k].relend, newgaplen );
			}
			pfac += pfac2 * g1->freq;
			pfac1 += g1->freq;
		}
		else if( pos1 == 0 )
		{
			pfac2 = 1.0;
			if( gaplen2j ) for( l=0; (g2=gaplen2j+l)->idatnext!=-1; l++ ) 
			{
				pos2 = g2->relend;
				if( pos2 == 0 && g2->len == g1->len+newgaplen ) pfac2 -= g2->freq;// kokode shuryou suru gap, gaplen1 ha kangaenai.
				if( pos2 != 0 && g2->len - (pos2-1) > g1->len+newgaplen ) pfac2 -= g2->freq;// keizoku suru gap, gaplen1 ha kangaenai.
			}
//			reporterr( "pfac2 in line 1056 = %f\n", pfac2 );
			pfac += pfac2 * g1->freq;
			pfac10 += g1->freq;
		}
	}

	pfac1 = 1.0 - pfac1 - pfac10;
	pfac2 = 1.0;
	if( gaplen2j ) for( l=0; (g2=gaplen2j+l)->idatnext!=-1; l++ ) 
	{
		pos2 = g2->relend;
		if( pos2 == 0 && g2->len == newgaplen ) pfac2 -= g2->freq;// kokode shuryou suru gap, gaplen1 ha kangaenai.
		if( pos2 != 0 && g2->len - (pos2-1) > newgaplen ) pfac2 -= g2->freq;// keizoku suru gap, gaplen1 ha kangaenai.
	}
	pfac += pfac1 * pfac2;


	return( pfac );

}


static double calcpfac_gapex_noidatend( Gaplen **gaplen1, Gaplen **gaplen2, int i, int j, int newgaplen, char *seq1, char *seq2, int disp )
{
	double pfac, pfac1, pfac2, pfac10;
	int k, l,  pos1, pos2;
	Gaplen *gaplen1i, *gaplen2j, *g1, *g2;

	gaplen1i = gaplen1[i];
	gaplen2j = gaplen2[j];

	pfac = 0.0;
	pfac2 = 0.0;
	if( gaplen2j ) for( k=0; (g2=gaplen2j+k)->idatnext!=-1; k++ )
	{
		if( (pos2=g2->relend) != 0 ) continue;

		pfac1 = 1.0;
		pfac10 = 1.0;
		if( gaplen1i ) for( l=0; (g1=gaplen1i+l)->idatnext!=-1; l++ )
		{
			pos1 = g1->relend;
			pfac10 -= g1->freq;
			if( newgaplen + g1->len - (pos1) > g2->len - (pos2) ) pfac1 -= g1->freq;
//			reporterr( "pfac1 = %f\n", pfac1 );
		}
		pfac += pfac1 * g2->freq;


/* ???? */
		if( newgaplen >= g2->len - (pos2-1) )  // >= or >??
		{
			pfac -= pfac10 * g2->freq;
//			reporterr( "Hit! pfac1 = %f\n", pfac1 );
		}
/* ???? */


//		if( gaplen2[j][k].relend == -1 ) pfac += gaplen2[j][k].freq;
	}

	return( pfac );
}


static double calcpfacnoidatend( Gaplen **gaplen1, Gaplen **gaplen2, int i, int j, char *seq1, char *seq2, int disp ) // seq1 to seq2 ha debug you
{
	double pfac, pfac1, pfac2;
	int k, l, pos1, pos2;
	Gaplen *gaplen1i, *gaplen2j, *g1, *g2;

	gaplen1i = gaplen1[i];
	gaplen2j = gaplen2[j];


	pfac1 = pfac2 = 0.0;
	if( gaplen1i ) for( k=0; (g1=gaplen1i+k)->idatnext!=-1; k++ )
	{
		if( (pos1=g1->relend) == 0 ) pfac1 += g1->freq;
	}

	if( gaplen2j ) for( l=0; (g2=gaplen2j+l)->idatnext!=-1; l++ ) // ososugi!  hash ni atode henkou
	{
		if( (pos2=g2->relend) == 0 ) pfac2 += g2->freq;
	}
	pfac = pfac1 * pfac2 + pfac1 * (1-pfac2) + pfac2 * (1-pfac1);

//	if( pfac ) reporterr( "i,j=%d,%d, Cancel (eq len)? pfac = %f -> ", i, j, pfac );
	if( gaplen1i ) for( k=0; (g1=gaplen1i+k)->idatnext!=-1; k++ ) // ososugi!  hash ni atode henkou
	{
		pos1=g1->relend;
		if( gaplen2j ) for( l=0; (g2=gaplen2j+l)->idatnext!=-1; l++ ) // ososugi!  hash ni atode henkou
		{
			pos2 = gaplen2j[l].relend;
			if     ( pos1 == 0 && pos2 == 0 && g1->len == g2->len ) pfac -= g1->freq * g2->freq;
			else if( pos1 == 0 && pos2 != 0 && g2->len - (pos2-1) > g1->len ) pfac -= g1->freq * g2->freq;
			else if( pos1 != 0 && pos2 == 0 && g1->len - (pos1-1) > g2->len ) pfac -= g1->freq * g2->freq;
		}
	}


	return( pfac );
}


static void extendgaplencompactx( Gaplen **cpy, Gaplen **orig, int start )
{
	Gaplen *opt, *cpt;
	int l, id;

//	if( start < 0 ) start = 0;

	if( orig[start] == NULL )
	{
		if( cpy[start] ) 
		{
			free( cpy[start] );
			cpy[start] = NULL;
		}
		return;
	}



	if( cpy[start] == NULL )
	{
		l = orig[start][0].npat;
	
		cpy[start] = realloc( cpy[start], (l+2) * sizeof( Gaplen ) );
	
		for( opt = orig[start],cpt = cpy[start]; opt->idatnext!=-1; )
			*cpt++ = *opt++;
		*cpt = *opt;
	}




	if( start == 0 ) return;
	if( cpy[start-1] == NULL ) return;


	for( l=0; orig[start][l].idatnext!=-1; l++ )
	{
		if( (id=orig[start][l].idatprev) == -1 ) continue;

//		if( cpy[start][l].relend != 0 ) cpy[start][l].len = cpy[start-1][id].len; // Shinchou ni
		cpy[start][l].len = cpy[start-1][id].len; // Shinchou ni

//		if( cpy[start][l].len != cpy[start-1][id].len )
	}

}



static void duplicategaplencompactx( Gaplen **cpy, Gaplen **orig, int maxlen, int start, int end )
{
	int i, l;


	if( start < 0 ) start = 0;
	for( i=start; i<=end; i++ )
	{
//		reporterr( "i=%d / %d\n", i, maxlen );
		if( cpy[i] == (Gaplen *)1 )
		{
			end = i-1;
			break;
//			reporterr( "Okashii! i=%d\n", i );
//			exit( 1 );
		}
		if( cpy[i] ) free( cpy[i] );
		cpy[i] = NULL;
	}

	for( i=start; i<=end; i++ )
	{
		if( orig[i] == NULL )
		{
			if( cpy[i] ) free( cpy[i] ); // muda dakedo 
			cpy[i] = NULL;
			continue;
		}

		l = orig[i][0].npat;

		cpy[i] = realloc( cpy[i], (l+2) * sizeof( Gaplen ) );
//		cpy[i] = calloc( sizeof( Gaplen ), l+2 );

		for( l=0; orig[i][l].idatnext!=-1; l++ )
		{
			cpy[i][l] = orig[i][l]; // freq ha pointer de copy
//			reporterr( "i=%d, l=%d, len=%d, freq=%f, relend=%d\n", i, l, cpy[i][l].len, cpy[i][l].freq, cpy[i][l].relend );
		}
		cpy[i][l] = orig[i][l]; // dekiru?
//		cpy[i][l].relend = -1;
//		cpy[i][l].len = -1;
	}

	return;
}





static void gaplenextendnoidatend( Gaplen **cpy, int gapstartpos, int insertionlen )
{
	int l, id, idn, pos, len;


	for( l=0; cpy[gapstartpos] && (id=cpy[gapstartpos][l].idatnext) !=-1; l++ )
	{
		len = cpy[gapstartpos][l].len + insertionlen;
//		reporterr( "ext\n" );
		for( pos=gapstartpos, idn=l; cpy[pos] != NULL && cpy[pos][idn].relend != 0; pos++ )
		{
//			reporterr( "%d, plus %d %d->%d\n", pos, insertionlen, cpy[pos][idn].len, cpy[pos][idn].len+insertionlen );
			cpy[pos][idn].len = len;
			idn = cpy[pos][idn].idatnext;
//			if( pos == gapstartpos + 1 ) break;
			break;
		}
//		reporterr( "end\n" );

		idn = cpy[gapstartpos][l].idatprev;
		if( gapstartpos != 0 && idn != -1 && cpy[gapstartpos-1] ) cpy[gapstartpos-1][idn].len = len;
	}
}



static void copygaplencompactx( Gaplen **cpy, Gaplen **orig, int seqlen, int gapstartpos, int insertionlen, int posincopy, int posinori )
{
	Gaplen *pt, *cpt;




	if( orig[posinori] == NULL ) return;

//	for( pt=orig[posinori],cpt=cpy[posincopy]; pt->relend==0; ) // zenhan ni relend=0 ga matomatteirukara.
	for( pt=orig[posinori],cpt=cpy[posincopy]; pt->idatnext!=-1; ) // kouhan mo copy
	{
		cpt++->len = pt++->len;
	}		




	if( gapstartpos == -1 ) gapstartpos = posincopy;
	gaplenextendnoidatend( cpy, gapstartpos, insertionlen );

}




static void freegaplenpartly( Gaplen **mtx, int startpos, int endpos )
{
	int i;
	Gaplen **pt;
	if( startpos < 0 ) startpos = 0;

	for( i=startpos; i<=endpos; i++ )
	{
		if( *(pt=mtx+i) == (Gaplen *)1 ) break;
		if( *pt ) free( *pt );
		*pt = NULL;
	}
}


double D__align( double **n_dynamicmtx, char **seq1, char **seq2, double *eff1, double *eff2, int icyc, int jcyc, int alloclen, int constraint, double *impmatch, char *sgap1, char *sgap2, char *egap1, char *egap2, int *chudanpt, int chudanref, int *chudanres, int headgp, int tailgp )
/* score no keisan no sai motokaraaru gap no atukai ni mondai ga aru */
{

//	int k;
	register int i, j;




	int lasti, lastj;      /* outgap == 0 -> lgth1, outgap == 1 -> lgth1+1 */
	int lgth1, lgth2;
	int resultlen;
	double wm = 0.0;   /* int ?????? */
	double g;
	double *currentw, *previousw;
//	double fpenalty = (double)penalty;
	double *wtmp;
	int *ijppt;
	double *mjpt, *prept, *curpt;
	int *mpjpt;
	static TLS double mi, *m;
	static TLS int **ijp;
	static TLS int mpi, *mp;
	static TLS double *w1, *w2;
	static TLS double *match;
	static TLS double *initverticalw;    /* kufuu sureba iranai */
	static TLS double *lastverticalw;    /* kufuu sureba iranai */
	static TLS char **mseq1;
	static TLS char **mseq2;
	static TLS char **mseq;
	static TLS double **cpmx1;
	static TLS double **cpmx2;
	static TLS int **intwork;
	static TLS double **doublework;
	static TLS int orlgth1 = 0, orlgth2 = 0;
	static TLS Gaplen **gaplen1 = NULL; // NULL ga iru to omou.
	static TLS Gaplen **gaplen2 = NULL; // NULL ga iru to omou.
	static TLS Gaplen ***gaplen1jprev = NULL;
	static TLS Gaplen ***gaplen2jprev = NULL;
	static TLS Gaplen ***gaplen1jcurr = NULL;
	static TLS Gaplen ***gaplen2jcurr = NULL;
	static TLS Gaplen ***gaplen1icurr = NULL;
	static TLS Gaplen ***gaplen2icurr = NULL;
	static TLS Gaplen ***gaplen1jbestkamo = NULL;
	static TLS Gaplen ***gaplen2jbestkamo = NULL;
	static TLS Gaplen ***gaplen1ibestkamo = NULL;
	static TLS Gaplen ***gaplen2ibestkamo = NULL;
	static TLS Gaplen ***gaplen1jbest = NULL;
	static TLS Gaplen ***gaplen2jbest = NULL;
	double fpenalty = (double)penalty;
	double fpenalty_shift = (double)penalty_shift;
	static TLS Gaplen ****gaplens = NULL;

	Gaplen ***gaplentmp = NULL;
	int *warpis = NULL;
	int *warpjs = NULL;
	int *warpi = NULL;
	int *warpj = NULL;
	int *prevwarpi = NULL;
	int *prevwarpj = NULL;
	double *wmrecords = NULL;
	double *prevwmrecords = NULL;
	int warpn = 0;
	int warpbase;
	double curm = 0.0;
	double *wmrecordspt, *wmrecords1pt, *prevwmrecordspt;
	int *warpipt, *warpjpt;
	int k;
	double pfac, pfactmp;
	int newgaplen;

//	for( i=0; i<icyc; i++ ) fprintf( stderr, "%s, %f\n", seq1[i], eff1[i] );
//	for( i=0; i<jcyc; i++ ) fprintf( stderr, "%s, %f\n", seq2[i], eff2[i] );

//	reporterr( "\nsizeof(gaplen) = %d\n", sizeof( Gaplen ) );
//	reporterr( "\nsizeof(int) = %d\n", sizeof( int ) );
//	reporterr( "\nsizeof(double) = %d\n", sizeof( double ) );
//	reporterr( "\nsizeof(double*) = %d\n", sizeof( double * ) );


	if( seq1 == NULL )
	{
		if( orlgth1 )
		{
//			fprintf( stderr, "## Freeing local arrays in D__align\n" );
			orlgth1 = 0;
			orlgth2 = 0;

			imp_match_init_strictD( NULL, 0, 0, 0, 0, NULL, NULL, NULL, NULL, NULL, NULL, NULL, NULL, 0, NULL, NULL, NULL, NULL, NULL, 0, 0 );

			free( mseq1 );
			free( mseq2 );
			FreeFloatVec( w1 );
			FreeFloatVec( w2 );
			FreeFloatVec( match );
			FreeFloatVec( initverticalw );
			FreeFloatVec( lastverticalw );

			FreeFloatVec( m );
			FreeIntVec( mp );

			FreeCharMtx( mseq );

			FreeFloatMtx( cpmx1 );
			FreeFloatMtx( cpmx2 );

			FreeFloatMtx( doublework );
			FreeIntMtx( intwork );



			free( gaplens );
			if( gaplen1ibestkamo ) FreeGaplenCub( gaplen1ibestkamo ); gaplen1ibestkamo = NULL;
			if( gaplen2ibestkamo ) FreeGaplenCub( gaplen2ibestkamo ); gaplen2ibestkamo = NULL;
			if( gaplen1icurr ) FreeGaplenCub( gaplen1icurr ); gaplen1icurr = NULL;
			if( gaplen2icurr ) FreeGaplenCub( gaplen2icurr ); gaplen2icurr = NULL;
   	                   
			if( gaplen1jprev ) FreeGaplenCub( gaplen1jprev ); gaplen1jprev = NULL;
			if( gaplen2jprev ) FreeGaplenCub( gaplen2jprev ); gaplen2jprev = NULL;
			if( gaplen1jcurr ) FreeGaplenCub( gaplen1jcurr ); gaplen1jcurr = NULL;
			if( gaplen2jcurr ) FreeGaplenCub( gaplen2jcurr ); gaplen2jcurr = NULL;
			if( gaplen1jbestkamo ) FreeGaplenCub( gaplen1jbestkamo ); gaplen1jbestkamo = NULL;
			if( gaplen2jbestkamo ) FreeGaplenCub( gaplen2jbestkamo ); gaplen2jbestkamo = NULL;
			if( gaplen1jbest ) FreeGaplenCub( gaplen1jbest ); gaplen1jbest = NULL;
			if( gaplen2jbest ) FreeGaplenCub( gaplen2jbest ); gaplen2jbest = NULL;
			if( gaplen1 ) FreeGaplenMtx( gaplen1, 1 ); gaplen1 = NULL;
			if( gaplen2 ) FreeGaplenMtx( gaplen2, 1 ); gaplen2 = NULL;
		}
		else
		{
//			fprintf( stderr, "## Not allocated\n" );
		}
		return( 0.0 );
	}


	lgth1 = strlen( seq1[0] );
	lgth2 = strlen( seq2[0] );


	reporterr( "%d x %d sequences, len=%d, %d\n", icyc, jcyc, lgth1, lgth2 );


	if( lgth1 == 0 && lgth2 == 0 )
		return( 0.0 );

	if( lgth1 == 0 )
	{
		for( i=0; i<icyc; i++ )
		{
			j = lgth2;
			seq1[i][j] = 0;
			while( j ) seq1[i][--j] = *newgapstr;
//			fprintf( stderr, "seq1[i] = %s\n", seq1[i] );
		}
		return( 0.0 );
	}

	if( lgth2 == 0 )
	{
		for( i=0; i<jcyc; i++ )
		{
			j = lgth1;
			seq2[i][j] = 0;
			while( j ) seq2[i][--j] = *newgapstr;
//			fprintf( stderr, "seq2[i] = %s\n", seq2[i] );
		}
		return( 0.0 );
	}

	warpbase = lgth1 + lgth2;
	warpis = NULL;
	warpjs = NULL;
	warpn = 0;



	if( trywarp )
	{
//		reporterr( "Not supported yet!\n" );
//		exit( 1 );
//		fprintf( stderr, "IN D__align, penalty_shift = %d\n", penalty_shift );
		if( headgp == 0 || tailgp == 0 )
		{
			fprintf( stderr, "At present, headgp and tailgp must be 1 to allow shift.\n" );
			exit( 1 );
		}
		wmrecords = AllocateFloatVec( lgth2+1 );
		warpi = AllocateIntVec( lgth2+1 );
		warpj = AllocateIntVec( lgth2+1 );
		prevwmrecords = AllocateFloatVec( lgth2+1 );
		prevwarpi = AllocateIntVec( lgth2+1 );
		prevwarpj = AllocateIntVec( lgth2+1 );
		for( i=0; i<lgth2+1; i++ ) wmrecords[i] = 0.0;
		for( i=0; i<lgth2+1; i++ ) prevwmrecords[i] = 0.0;
		for( i=0; i<lgth2+1; i++ ) prevwarpi[i] = -warpbase;
		for( i=0; i<lgth2+1; i++ ) prevwarpj[i] = -warpbase;
		for( i=0; i<lgth2+1; i++ ) warpi[i] = -warpbase;
		for( i=0; i<lgth2+1; i++ ) warpj[i] = -warpbase;
	}


	if( orlgth1 == 0 )
	{
		mseq1 = AllocateCharMtx( njob, 0 );
		mseq2 = AllocateCharMtx( njob, 0 );
	}

	if( lgth1 > orlgth1 || lgth2 > orlgth2 )
	{
		int ll1, ll2;


		if( orlgth1 > 0 && orlgth2 > 0 )
		{
			FreeFloatVec( w1 );
			FreeFloatVec( w2 );
			FreeFloatVec( match );
			FreeFloatVec( initverticalw );
			FreeFloatVec( lastverticalw );

			FreeFloatVec( m );
			FreeIntVec( mp );

			FreeCharMtx( mseq );

			FreeFloatMtx( cpmx1 );
			FreeFloatMtx( cpmx2 );

			FreeFloatMtx( doublework );
			FreeIntMtx( intwork );


			free( gaplens );

			if( gaplen1ibestkamo ) FreeGaplenCub( gaplen1ibestkamo ); gaplen1ibestkamo = NULL;
			if( gaplen2ibestkamo ) FreeGaplenCub( gaplen2ibestkamo ); gaplen2ibestkamo = NULL;
			if( gaplen1icurr ) FreeGaplenCub( gaplen1icurr ); gaplen1icurr = NULL;
			if( gaplen2icurr ) FreeGaplenCub( gaplen2icurr ); gaplen2icurr = NULL;
   	                   
			if( gaplen1jcurr ) FreeGaplenCub( gaplen1jcurr ); gaplen1jcurr = NULL;
			if( gaplen1jprev ) FreeGaplenCub( gaplen1jprev ); gaplen1jprev = NULL;
			if( gaplen2jcurr ) FreeGaplenCub( gaplen2jcurr ); gaplen2jcurr = NULL;
			if( gaplen2jprev ) FreeGaplenCub( gaplen2jprev ); gaplen2jprev = NULL;
			if( gaplen1jbestkamo ) FreeGaplenCub( gaplen1jbestkamo ); gaplen1jbestkamo = NULL;
			if( gaplen2jbestkamo ) FreeGaplenCub( gaplen2jbestkamo ); gaplen2jbestkamo = NULL;
			if( gaplen1jbest ) FreeGaplenCub( gaplen1jbest ); gaplen1jbest = NULL;
			if( gaplen2jbest ) FreeGaplenCub( gaplen2jbest ); gaplen2jbest = NULL;
			if( gaplen1 ) FreeGaplenMtx( gaplen1, 1 ); gaplen1 = NULL;
			if( gaplen2 ) FreeGaplenMtx( gaplen2, 1 ); gaplen2 = NULL;


		}

		ll1 = MAX( (int)(1.3*lgth1), orlgth1 ) + 100;
		ll2 = MAX( (int)(1.3*lgth2), orlgth2 ) + 100;


		w1 = AllocateFloatVec( ll2+2 );
		w2 = AllocateFloatVec( ll2+2 );
		match = AllocateFloatVec( ll2+2 );

		initverticalw = AllocateFloatVec( ll1+2 );
		lastverticalw = AllocateFloatVec( ll1+2 );

		m = AllocateFloatVec( ll2+2 );
		mp = AllocateIntVec( ll2+2 );

		mseq = AllocateCharMtx( njob, ll1+ll2 );

		cpmx1 = AllocateFloatMtx( nalphabets, ll1+2 );
		cpmx2 = AllocateFloatMtx( nalphabets, ll2+2 );

		doublework = AllocateFloatMtx( MAX( ll1, ll2 )+2, nalphabets ); 
		intwork = AllocateIntMtx( MAX( ll1, ll2 )+2, nalphabets+1 ); 


		orlgth1 = ll1 - 100;
		orlgth2 = ll2 - 100;


//		reporterr( "Allocating gaplen1 and gaplen2\n" );
		gaplen1 = (Gaplen ** )calloc( ll1+2, sizeof( Gaplen * ) );
		gaplen1[ll1+1] = (Gaplen *)1;
		gaplen2 = (Gaplen ** )calloc( ll2+2, sizeof( Gaplen * ) );
		gaplen2[ll2+1] = (Gaplen *)1;


//		reporterr( "Allocating gaplen*\n" );
		gaplen1ibestkamo = (Gaplen ***)calloc( (ll1+2), sizeof( Gaplen **) );
		gaplen2ibestkamo = (Gaplen ***)calloc( (ll1+2), sizeof( Gaplen **) );
		gaplen1icurr = (Gaplen ***)calloc( (ll1+2), sizeof( Gaplen **) );
		gaplen2icurr = (Gaplen ***)calloc( (ll1+2), sizeof( Gaplen **) );
		gaplen1jbestkamo = (Gaplen ***)calloc( (ll2+2), sizeof( Gaplen **) );
		gaplen2jbestkamo = (Gaplen ***)calloc( (ll2+2), sizeof( Gaplen **) );
		gaplen1jbest = (Gaplen ***)calloc( (ll2+2), sizeof( Gaplen **) );
		gaplen2jbest = (Gaplen ***)calloc( (ll2+2), sizeof( Gaplen **) );
		gaplen1jcurr = (Gaplen ***)calloc( (ll2+2), sizeof( Gaplen **) );
		gaplen2jcurr = (Gaplen ***)calloc( (ll2+2), sizeof( Gaplen **) );
		gaplen1jprev = (Gaplen ***)calloc( (ll2+2), sizeof( Gaplen **) );
		gaplen2jprev = (Gaplen ***)calloc( (ll2+2), sizeof( Gaplen **) );

		gaplens = calloc( sizeof( Gaplen ***), 12 );
		gaplens[0] = gaplen1ibestkamo;
		gaplens[1] = gaplen2ibestkamo;
		gaplens[2] = gaplen1icurr;
		gaplens[3] = gaplen2icurr;
		gaplens[4] = gaplen1jbestkamo;
		gaplens[5] = gaplen2jbestkamo;
		gaplens[6] = gaplen1jbest;
		gaplens[7] = gaplen2jbest;
		gaplens[8] = gaplen1jcurr;
		gaplens[9] = gaplen2jcurr;
		gaplens[10] = gaplen1jprev;
		gaplens[11] = gaplen2jprev;
//		reporterr( "Allocation end\n" );
	}

	{
		int ll1 = lgth1;
		int ll2 = lgth2;

//		reporterr( "Allocating gaplen*i\n" );
		for(i=0; i<ll1+1; i++ ) 
		{
			gaplen1ibestkamo[i] = (Gaplen **)calloc( ll1+2-i, sizeof( Gaplen * ) );
			for( k=0; k<ll1+1-i; k++ ) gaplen1ibestkamo[i][k] = NULL;
			gaplen1ibestkamo[i][k] = (Gaplen *)1;

			gaplen2ibestkamo[i] = (Gaplen **)calloc( ll2+2, sizeof( Gaplen * ) );
			for( k=0; k<ll2+1; k++ ) gaplen2ibestkamo[i][k] = NULL;
			gaplen2ibestkamo[i][k] = (Gaplen *)1;

			gaplen1icurr[i] = (Gaplen **)calloc( ll1+2-i, sizeof( Gaplen * ) );
			for( k=0; k<ll1+1-i; k++ ) gaplen1icurr[i][k] = NULL;
			gaplen1icurr[i][k] = (Gaplen *)1;

			gaplen2icurr[i] = (Gaplen **)calloc( ll2+2, sizeof( Gaplen * ) );
			for( k=0; k<ll2+1; k++ ) gaplen2icurr[i][k] = NULL;
			gaplen2icurr[i][k] = (Gaplen *)1;
		}
		gaplen1ibestkamo[ll1+1] = NULL;
		gaplen2ibestkamo[ll1+1] = NULL;
		gaplen1icurr[ll1+1] = NULL;
		gaplen2icurr[ll1+1] = NULL;
	
//		reporterr( "Allocating gaplen*j\n" );
		for(i=0; i<ll2+1; i++ ) 
		{
			gaplen1jbestkamo[i] = (Gaplen **)calloc( ll1+2, sizeof( Gaplen * ) );
			for( k=0; k<ll1+1; k++ ) gaplen1jbestkamo[i][k] = NULL;
			gaplen1jbestkamo[i][k] = (Gaplen *)1;

			gaplen2jbestkamo[i] = (Gaplen **)calloc( ll2+2-i, sizeof( Gaplen * ) );
			for( k=0; k<ll2+1-i; k++ ) gaplen2jbestkamo[i][k] = NULL;
			gaplen2jbestkamo[i][k] = (Gaplen *)1;

			gaplen1jbest[i] = (Gaplen **)calloc( ll1+2, sizeof( Gaplen * ) );
			for( k=0; k<ll1+1; k++ ) gaplen1jbest[i][k] = NULL;
			gaplen1jbest[i][k] = (Gaplen *)1;

			gaplen2jbest[i] = (Gaplen **)calloc( ll2+2-i, sizeof( Gaplen * ) );
			for( k=0; k<ll2+1-i; k++ ) gaplen2jbest[i][k] = NULL;
			gaplen2jbest[i][k] = (Gaplen *)1;

			gaplen1jcurr[i] = (Gaplen **)calloc( ll1+2, sizeof( Gaplen * ) );
			for( k=0; k<ll1+1; k++ ) gaplen1jcurr[i][k] = NULL;
			gaplen1jcurr[i][k] = (Gaplen *)1;

			gaplen2jcurr[i] = (Gaplen **)calloc( ll2+2-i, sizeof( Gaplen * ) );
			for( k=0; k<ll2+1-i; k++ ) gaplen2jcurr[i][k] = NULL;
			gaplen2jcurr[i][k] = (Gaplen *)1;

			gaplen1jprev[i] = (Gaplen **)calloc( ll1+2, sizeof( Gaplen * ) );
			for( k=0; k<ll1+1; k++ ) gaplen1jprev[i][k] = NULL;
			gaplen1jprev[i][k] = (Gaplen *)1;

			gaplen2jprev[i] = (Gaplen **)calloc( ll2+2-i, sizeof( Gaplen * ) );
			for( k=0; k<ll2+1-i; k++ ) gaplen2jprev[i][k] = NULL;
			gaplen2jprev[i][k] = (Gaplen *)1;

		}
		gaplen1jbestkamo[ll2+1] = NULL;
		gaplen2jbestkamo[ll2+1] = NULL;
		gaplen1jbest[ll2+1] = NULL;
		gaplen2jbest[ll2+1] = NULL;
		gaplen1jcurr[ll2+1] = NULL;
		gaplen2jcurr[ll2+1] = NULL;
		gaplen1jprev[ll2+1] = NULL;
		gaplen2jprev[ll2+1] = NULL;
	}





/* maikai allocate */


	for( i=0; i<icyc; i++ )
	{
		mseq1[i] = mseq[i];
		seq1[i][lgth1] = 0;
	}
	for( j=0; j<jcyc; j++ )
	{
		mseq2[j] = mseq[icyc+j];
		seq2[j][lgth2] = 0;
	}


	if( orlgth1 > commonAlloc1 || orlgth2 > commonAlloc2 )
	{
		int ll1, ll2;

		if( commonAlloc1 && commonAlloc2 )
		{
			FreeIntMtx( commonIP );
		}

		ll1 = MAX( orlgth1, commonAlloc1 );
		ll2 = MAX( orlgth2, commonAlloc2 );


		commonIP = AllocateIntMtx( ll1+10, ll2+10 );


		commonAlloc1 = ll1;
		commonAlloc2 = ll2;
	}
	ijp = commonIP;


	cpmx_calc_new( seq1, cpmx1, eff1, lgth1, icyc );
	cpmx_calc_new( seq2, cpmx2, eff2, lgth2, jcyc );


//	reporterr( "Counting gaplen\n" );
	gaplencount( icyc, lgth1, gaplen1, seq1, eff1 );
	gaplencount( jcyc, lgth2, gaplen2, seq2, eff2 );
//	reporterr( "done.\n" );


	for( i=0; i<lgth1+1; i++ ) for( j=0; j<lgth2+1; j++ )
	{
	}





	for( i=0; i<1; i++ )
	{
//		duplicategaplencompactx( gaplen1icurr[i], gaplen1, lgth1, i-0, lgth1 ); //originally, 0, lgth1
//
//		duplicategaplencompactx( gaplen1icurr[i], gaplen1+i, lgth1-i, 0, lgth1-i ); // half
		duplicategaplencompactx( gaplen1icurr[i], gaplen1+i, lgth1-i, 0, 1 ); //  0, 1  hitsuyou


//		duplicategaplencompactx( gaplen2icurr[i], gaplen2, lgth2, 0, lgth2 ); // ichiou zenbu
		duplicategaplencompactx( gaplen2icurr[i], gaplen2, lgth2, 0, 0 );


		copygaplencompactx( gaplen2icurr[i], gaplen2, lgth2, 0, i, 0, 0 ); // -> zurasu -> error?


//		duplicategaplencompactx( gaplen1ibestkamo[i], gaplen1, lgth1, 0, 1 );
//		duplicategaplencompactx( gaplen1ibestkamo[i], gaplen1+i, lgth1-i, 0, 1 ); // half
		duplicategaplencompactx( gaplen1ibestkamo[i], gaplen1+i, lgth1-i, 0, 0 ); // half
//		duplicategaplencompactx( gaplen2ibestkamo[i], gaplen2, lgth2, 0, lgth2 );
		duplicategaplencompactx( gaplen2ibestkamo[i], gaplen2, lgth2, 0, 0 );
//		copygaplenrestricted( gaplen2ibestkamo[i], gaplen2, lgth2, 0, i, 0, 0 ); // -> zurasu -> error?
//		copygaplenrestricted_zurasu( gaplen2ibestkamo[i], gaplen2, lgth2, 0, i, 0, lgth2, 0, lgth2 ); // -> zurasu -> error?
		copygaplencompactx( gaplen2ibestkamo[i], gaplen2, lgth2, 0, i, 0, 0 ); // -> zurasu -> error?
	}

//	reporterr( "Duplicating gaplen*j*curr \n" );
//	int nduplicated = 0;
	for( j=0; j<lgth2+1; j++ )
//	for( j=0; j<1; j++ )
	{

//		reporterr( "1jcurr?\n" );
//		duplicategaplencompactx( gaplen1jcurr[j], gaplen1, lgth1, 0, lgth1 ); // test
		duplicategaplencompactx( gaplen1jcurr[j], gaplen1, lgth1, 0, 0 ); // dame?
//		reporterr( "done\n" );
//		duplicategaplencompactx( gaplen1jcurr[j], gaplen1, lgth1, 0, 0 ); //test

//		duplicategaplencompactx( gaplen2jcurr[j], gaplen2, lgth2, j-0, lgth2 ); // full
//		duplicategaplencompactx( gaplen2jcurr[j], gaplen2+j, lgth2-j, 0, lgth2-j ); //half! KOKO????
//reporterr( "starting suspicious duplication\n" );
		duplicategaplencompactx( gaplen2jcurr[j], gaplen2+j, lgth2-j, 0, 0 ); //half!
//reporterr( "starting suspicious copy\n" );
		copygaplencompactx( gaplen1jcurr[j], gaplen1, lgth1, 0, j, 0, 0 ); // TEST
//reporterr( "finished\n" );

//		reporterr( "Checking gaplen1jcurr[%d]\n", j );
//		checkgaplen( gaplen1jcurr[j], 100 );
//		reporterr( "Checking gaplen2jcurr[%d]\n", j );
//		checkgaplen( gaplen2jcurr[j], 100 );
	}

//	reporterr( "nduplicated (corrected) = %d\n", nduplicated );

//	reporterr( "Duplicating gaplen*j*prev \n\n" );
	for( j=0; j<lgth2+1; j++ ) // allocate nominotame, atode uwagaki
	{
//		duplicategaplencompactx( gaplen1jprev[j], gaplen1, lgth1, 0, lgth1 );
		duplicategaplencompactx( gaplen1jprev[j], gaplen1, lgth1, 0, 0 ); // TEST
//		duplicategaplencompactx( gaplen2jprev[j], gaplen2, lgth2, j-0, lgth2 ); // originally, 0,lgth2
//		duplicategaplencompactx( gaplen2jprev[j], gaplen2+j, lgth2-j, 0, lgth2-j ); // half
		duplicategaplencompactx( gaplen2jprev[j], gaplen2+j, lgth2-j, 0, 0 ); // half


		copygaplencompactx( gaplen1jprev[j], gaplen1, lgth1, 0, j, 0, 0 ); // wasuretetakamo


	}


//	reporterr( "Duplicating gaplen*j*best \n\n" );

	for( j=0; j<lgth2+1; j++ )
//	for( j=0; j<1; j++ )
	{
//		duplicategaplencompactx( gaplen1jbestkamo[j], gaplen1, lgth1, 0, lgth1 ); // KOKO
//		duplicategaplencompactx( gaplen1jbestkamo[j], gaplen1, lgth1, 0, 0 ); // test
//		duplicategaplencompactx( gaplen1jbestkamo[j], gaplen1, lgth1, 0, 1 );
		duplicategaplencompactx( gaplen1jbestkamo[j], gaplen1, lgth1, 0, 0 );


//		duplicategaplencompactx( gaplen1jbestkamo[j], gaplen1, lgth1, 0, 1 );
//		duplicategaplencompactx( gaplen2jbestkamo[j], gaplen2, lgth2, j-0, j+1 ); // originally, 0, j+1
		duplicategaplencompactx( gaplen2jbestkamo[j], gaplen2+j, lgth2-j, 0, 1 ); // half!
		copygaplencompactx( gaplen1jbestkamo[j], gaplen1, lgth1, 0, j, 0, 0 ); // TEST

//		duplicategaplencompactx( gaplen1jbest[j], gaplen1, lgth1, 0, lgth1 ); // KOKO
		duplicategaplencompactx( gaplen1jbest[j], gaplen1, lgth1, 0, 0 ); // test
//		duplicategaplencompactx( gaplen2jbest[j], gaplen2, lgth2,j-0, j+1 ); // originally, 0,j+1
		duplicategaplencompactx( gaplen2jbest[j], gaplen2+j, lgth2-j, 0, 1 ); // half!
		copygaplencompactx( gaplen1jbest[j], gaplen1, lgth1, 0, j, 0, 0 ); // TEST


	}

//	reporterr( "Duplication end\n" );






//	showgaplen( gaplen1jcurr[50], lgth2 );

	currentw = w1;
	previousw = w2;

	match_calc( n_dynamicmtx, initverticalw, cpmx2, cpmx1, 0, lgth1, doublework, intwork, 1 );
	if( constraint )
		imp_match_out_vead_tate( initverticalw, 0, lgth1 ); // 060306

	match_calc( n_dynamicmtx, currentw, cpmx1, cpmx2, 0, lgth2, doublework, intwork, 1 );
	if( constraint )
		imp_match_out_vead( currentw, 0, lgth2 ); // 060306

	for( j=1; j<lgth2+1; j++ )
	{
		pfac = calcpfac_gap_noidatend( gaplen1, gaplen2, j, 0, j, seq1[0], seq2[0], 0 ); 
//		reporterr( "computing initial end gap penalty for %c-%c, i=0, j=%d, pfac=%f\n", seq1[0][0], seq2[0][j], j, pfac );
//		reporterr( "%c-%c, i=0, j=%d, currentw[j]=%f -> ", seq1[0][0], seq2[0][j], j, currentw[j] );
		currentw[j] += fpenalty * pfac; // tekitou
//		reporterr( " %f\n", currentw[j] );
	}
	for( i=1; i<lgth1+1; i++ )
	{
		pfac = calcpfac_gap_noidatend( gaplen2, gaplen1, i, 0, i, seq2[0], seq1[0], 0 );
//		reporterr( "computing initial end gap penalty for %c-%c, i=%d, j=0, pfac=%f\n", seq1[0][i], seq2[0][0], i, pfac );
		initverticalw[i] += fpenalty * pfac; // tekitou
	}



	for( j=1; j<lgth2+1; ++j ) 
	{


		pfac = calcpfac_gapex_noidatend( gaplen2, gaplen1, j, 1, j, seq2[0], seq1[0], 1 );
		m[j] = currentw[j-1] + fpenalty * pfac; 
		mp[j] = 0;
	}
	if( lgth2 == 0 )
		lastverticalw[0] = 0.0; // Falign kara yobaretatoki kounarukanousei ari
	else
		lastverticalw[0] = currentw[lgth2-1];

	if( tailgp ) lasti = lgth1+1; else lasti = lgth1;
	lastj = lgth2+1;


	for( i=1; i<lasti; i++ )
	{
//		reporterr( "i = %d\n", i );

//		reporterr( "err1? i=%d/%d\n", i, lgth1 );


		wtmp = previousw; 
		previousw = currentw;
		currentw = wtmp;

		previousw[0] = initverticalw[i-1];

		gaplentmp = gaplen1jprev;
		gaplen1jprev = gaplen1jcurr;
		gaplen1jcurr = gaplentmp;

		gaplentmp = gaplen2jprev;
		gaplen2jprev = gaplen2jcurr;
		gaplen2jcurr = gaplentmp;


//		reporterr( "err2? i=%d/%d\n", i, lgth1 );

//		duplicategaplencompactx( gaplen1icurr[i], gaplen1, lgth1, i, i+1 ); //originally 0, i+1
//		reporterr( "gaplen+0=\n");
//		showgaplen( gaplen1, 10 );
//		reporterr( "i=%d, lgth1=%d, lgth1-i=%d, gaplen+i-1=\n", i, lgth1, lgth1-i );
//		showgaplen( gaplen1+i-1, 100 );
		duplicategaplencompactx( gaplen1icurr[i], gaplen1+i, lgth1-i, 0, 1 ); // half!!
//		duplicategaplencompactx( gaplen2icurr[i], gaplen2, lgth2, 0, lgth2 ); // KOKO
		duplicategaplencompactx( gaplen2icurr[i], gaplen2, lgth2, 0, 0 ); // test
		copygaplencompactx( gaplen2icurr[i], gaplen2, lgth2, 0, i, 0, 0 ); // IRU? TEST



//		duplicategaplencompactx( gaplen1ibestkamo[i], gaplen1, lgth1, i, i+1 ); //originally 0, i+1
		duplicategaplencompactx( gaplen1ibestkamo[i], gaplen1+i, lgth1-i, 0, 1 ); //half
//		duplicategaplencompactx( gaplen2ibestkamo[i], gaplen2, lgth2, 0, lgth2 ); // ORIGINALLY, 0, lgth2
		duplicategaplencompactx( gaplen2ibestkamo[i], gaplen2, lgth2, 0, 0 ); // ORIGINALLY, 0, lgth2
//		copygaplenrestricted( gaplen2ibestkamo[i], gaplen2, lgth2, 0, i, lgth2, 0, 0 ); // IRU? // TEST
		copygaplencompactx( gaplen2ibestkamo[i], gaplen2, lgth2, 0, i, 0, 0 ); // IRU? // TEST

		extendgaplencompactx( gaplen1jprev[0], gaplen1, i ); // ???


//		addnewgaplen( gaplen1jprev[0], gaplen1icurr[i-1], gaplen1, lgth1, -1, 0 );
//		addnewgaplen( gaplen2jprev[0], gaplen2icurr[i-1], gaplen2, lgth2, -1, 0 );
//		copygaplenrestricted( gaplen1jprev[0], gaplen1icurr[i-1], lgth1, -1, 0, i, i ); // i-1, i da to omou.
		copygaplencompactx( gaplen1jprev[0], gaplen1icurr[i-1], lgth1-i, -1, 0, i, 1 ); // half? lgth1-i?
//		copygaplenrestricted( gaplen2jprev[0], gaplen2icurr[i-1], lgth2, -1, 0, 0, 0 );
		copygaplencompactx( gaplen2jprev[0], gaplen2icurr[i-1], lgth2-j, -1, 0, 0, 0 ); // half?? lgth2-j?


		match_calc( n_dynamicmtx, currentw, cpmx1, cpmx2, i, lgth2, doublework, intwork, 0 );
		if( constraint )
		{
//			fprintf( stderr, "Calling imp_match_calc (o) lgth = %d, i = %d\n", lgth1, i );
			imp_match_out_vead( currentw, i, lgth2 );
		}
		currentw[0] = initverticalw[i];

	
//		mi = previousw[0] + ogcp2[1]; mpi = 0;





		pfac = calcpfac_gapex_noidatend( gaplen1, gaplen2, i, 1, i, seq1[0], seq2[0], 1 );
		mi = previousw[0] + fpenalty * pfac; 
		mpi=0;
		ijppt = ijp[i] + 1;
		mjpt = m + 1;
		prept = previousw;
		curpt = currentw + 1;
		mpjpt = mp + 1;

	
		if( trywarp )
		{
			prevwmrecordspt = prevwmrecords;
			wmrecordspt = wmrecords+1;
			wmrecords1pt = wmrecords;
			warpipt = warpi + 1;
			warpjpt = warpj + 1;
		}




//		reporterr( "\n\ni=%d, %c\n", i, seq1[0][i] );
		for( j=1; j<lastj; j++ )
		{



// Hitsuyou na bun dake tsuika

//			reporterr( "extending gaplen1icurr\n" );
			extendgaplencompactx( gaplen1icurr[i-1], gaplen1+i-1, 1 ); // iruhazu
//			reporterr( "extending gaplen2icurr\n" );
			extendgaplencompactx( gaplen2icurr[i-1], gaplen2, j ); // iruhazu
//			reporterr( "extending gaplen1jprev[j-1], j-1=%d\n", j-1 );
			extendgaplencompactx( gaplen1jprev[j-1], gaplen1, i );
//			reporterr( "extending gaplen1jcurr, j-1=%d\n", j-1 );
			extendgaplencompactx( gaplen1jcurr[j-1], gaplen1, i );
//			reporterr( "extending gaplen2jprev\n" );
			extendgaplencompactx( gaplen2jprev[j-1], gaplen2+j-1, 1 );
//			reporterr( "extending gaplen2jcurr\n" );
			extendgaplencompactx( gaplen2jcurr[j-1], gaplen2+j-1, 1 );
//			reporterr( "extending gaplen1jbest[j-1]\n" );
			extendgaplencompactx( gaplen1jbest[j-1], gaplen1, i );
//			reporterr( "extending gaplen1jbestkamo[j-1]\n" );
			extendgaplencompactx( gaplen1jbestkamo[j-1], gaplen1, i );
//			reporterr( "extending gaplen1jprev[mpi], j-1=%d\n", j-1 );
			extendgaplencompactx( gaplen1jprev[mpi], gaplen1, i ); // full
//			reporterr( "extending gaplen2jprev[mpi]\n" );
			extendgaplencompactx( gaplen2jprev[mpi], gaplen2+mpi, j-mpi ); // half
//			reporterr( "extending gaplen1ibestkamo[i-1]\n" );
			extendgaplencompactx( gaplen1ibestkamo[i-1], gaplen1+i-1, 1 );
//			reporterr( "extending gaplen2ibestkamo[i-1]\n" );
			extendgaplencompactx( gaplen2ibestkamo[i-1], gaplen2, j );






//			pfac = calcpfac( gaplen1jprev[j-1], gaplen2jprev[j-1], i, j, seq1[0], seq2[0] );
//reporterr( "#### COMPACT, i,j=%d,%d\n", i, j );
			pfac = calcpfacnoidatend( gaplen1jprev[j-1], gaplen2jprev[j-1], i, 1, seq1[0], seq2[0]+j, one ); // 1j->full, 2j->half
//if( i==50 && j==135 ) exit( 1 );


//			reporterr( "i,j=%d,%d, *prept = %f\n", i, j, *prept );

			wm = *prept + fpenalty * pfac;
			*ijppt = 0;


			newgaplen = j-mpi-1;


//if( i == 53 && j == 93 ) exit( 1 );




//			pfac = calcpfac_gap_incomplete( gaplen1ibestkamo[i-1], gaplen2ibestkamo[i-1], newgaplen, i, j, seq1[0], seq2[0], 0 ); // i-1
			pfac = calcpfac_gap_noidatend( gaplen1ibestkamo[i-1], gaplen2ibestkamo[i-1], newgaplen, 1, j, seq1[0]+i-1, seq2[0], 0 ); // i-1




			if( (g=mi+fpenalty*pfac) > wm )
			{
				wm = g;
				*ijppt = -( j - mpi );
			}


//			if( (g=*mjpt+ fgcp1va* *gf2pt) > wm )

//			sfac = 0.0;



//			if( (g=*prept + fpenalty * sfac ) >= mi )
			if( (g=*prept ) >= mi )
			{
//				mpibk = mpi;
//				mi = g - fpenalty * sfac;
				mi = g;
				mpi = j-1;

//				freegaplenpartly( gaplen1ibestkamo[i-1], 0, i-1 );
				freegaplenpartly( gaplen2ibestkamo[i-1], j-3, j-2 );
//				freegaplenpartly( gaplen1jprev[mpibk], 0, lgth2 ); // full
//				freegaplenpartly( gaplen2jprev[mpibk], 0, lgth2-mpibk ); // half
//				if( gaplen1jprev[mpibk] ) FreeGaplenMtx( gaplen1jprev[mpibk], 0 );
//				gaplen1jprev[mpibk] = NULL;
//				if( gaplen2jprev[mpibk] ) FreeGaplenMtx( gaplen2jprev[mpibk], 0 );
//				gaplen2jprev[mpibk] = NULL;


//				addnewgaplen( gaplen1ibestkamo[i-1], gaplen1jprev[j-1], gaplen1, lgth1, -1, 0 );
//				addnewgaplen( gaplen2ibestkamo[i-1], gaplen2jprev[j-1], gaplen2, lgth2, -1, 0 );
//				copygaplenrestricted( gaplen1ibestkamo[i-1], gaplen1jprev[j-1], lgth1, -1, 0, i, i ); // i-1, i
				copygaplencompactx( gaplen1ibestkamo[i-1], gaplen1jprev[j-1], lgth1, -1, 0, 1, i ); // half
//				copygaplenrestricted( gaplen2ibestkamo[i-1], gaplen2jprev[j-1], lgth2, -1, 0, j, j ); // mpi, j
				copygaplencompactx( gaplen2ibestkamo[i-1], gaplen2jprev[j-1], lgth2, -1, 0, j, 1 ); //half


			}






//			reporterr( "g=%f, *prept=%f, mi=%f\n", g, *prept, mi );




//			pfac = calcpfac_gapex( gaplen1ibestkamo[i-1], gaplen2ibestkamo[i-1], i, j, j-mpi, seq1[0], seq2[0], 1 ); // i-1 
			pfac = calcpfac_gapex_noidatend( gaplen1ibestkamo[i-1], gaplen2ibestkamo[i-1], 1, j, j-mpi, seq1[0]+i, seq2[0], 1 ); // 1ibest->half, 2ibest->full







//			reporterr( "mi = %f -> ", mi );
			mi += fpenalty * pfac;
//			reporterr( "mi = %f\n", mi );


//			reporterr( "using %d-%d, %d, %d\n", *mpjpt, j-1, i, j );
			newgaplen = i-*mpjpt-1;
//			pfac = calcpfac_gap_incomplete( gaplen2jbestkamo[j-1], gaplen1jbestkamo[j-1], newgaplen, j, i, seq2[0], seq1[0], 0 ); // j-1 deha???


			pfac = calcpfac_gap_noidatend( gaplen2jbestkamo[j-1], gaplen1jbestkamo[j-1], newgaplen, 1, i, seq2[0]+j-1, seq1[0], 1 ); // 2jbestkamo->half, 1jbestkamo->full

			if( (g=*mjpt + fpenalty*pfac) > wm )
			{
				wm = g;
				*ijppt = +( i - *mpjpt );


				freegaplenpartly( gaplen1jbest[j-1], i-3, i-2 );
//				freegaplenpartly( gaplen2jbest[j-1], j-3, j-2 );


//				addnewgaplen( gaplen1jbest[j-1], gaplen1jbestkamo[j-1], gaplen1, lgth1, -1, 0 );
//				addnewgaplen( gaplen2jbest[j-1], gaplen2jbestkamo[j-1], gaplen2, lgth2, -1, 0 );
				copygaplencompactx( gaplen1jbest[j-1], gaplen1jbestkamo[j-1], lgth1, -1, 0, i, i );// *mpjpt, i
//				copygaplenrestricted( gaplen2jbest[j-1], gaplen2jbestkamo[j-1], lgth2, -1, 0, j, j ); // j-1, j
				copygaplencompactx( gaplen2jbest[j-1], gaplen2jbestkamo[j-1], lgth2, -1, 0, 1, 1 ); // half!




			}


//			extendgaplenpartly( gaplen1jbest[j-1], gaplen1, i, i ); // tmptmptmp
//			extendgaplenpartly( gaplen2jbest[j-1], gaplen2, 0, 0 ); // tmptmptmp

//			sfac = 0.0;


//			if( (g=*prept + fpenalty * sfac ) >= *mjpt )
			if( (g=*prept ) >= *mjpt )
			{
//				*mjpt = g - fpenalty * sfac;
				*mjpt = g;
				*mpjpt = i-1;


				freegaplenpartly( gaplen1jbestkamo[j-1], i-3, i-2 );
//				freegaplenpartly( gaplen2jbestkamo[j-1], j-3, j-2 );


//				addnewgaplen( gaplen1jbestkamo[j-1], gaplen1jprev[j-1], gaplen1, lgth1, -1, 0 );
//				addnewgaplen( gaplen2jbestkamo[j-1], gaplen2jprev[j-1], gaplen2, lgth2, -1, 0 );
//				reporterr( "copying gaplen1jbestkamo[%d-1] from galpen1jprev, j=%d, i=%d\n", j, j, i );
				copygaplencompactx( gaplen1jbestkamo[j-1], gaplen1jprev[j-1], lgth1, -1, 0, i, i ); // *mpjpt, i
//				copygaplenrestricted( gaplen2jbestkamo[j-1], gaplen2jprev[j-1], lgth2, -1, 0, j, j ); // j-1, j
//				copygaplencompactx( gaplen2jbestkamo[j-1], gaplen2jprev[j-1], lgth2, -1, 0, j, 1 ); // half!
//				reporterr( "copying gaplen2jbestkamo[%d-1] from galpen2jprev\n", j );
				copygaplencompactx( gaplen2jbestkamo[j-1], gaplen2jprev[j-1], lgth2-j, -1, 0, 1, 1 ); // ryouhou half!


//				if( j==2 && i==1 ) exit( 1 );



			}

//			extendgaplenpartly( gaplen1ibestkamo[i-1], gaplen1, 0, 0 ); // tmptmptmp
//			extendgaplenpartly( gaplen2ibestkamo[i-1], gaplen2, j, j ); // tmptmptmp


//			extendgaplenpartly( gaplen1jbestkamo[j-1], gaplen1, i, i ); // tmptmptmp
//			extendgaplenpartly( gaplen2jbestkamo[j-1], gaplen2, 0, 0 ); // tmptmptmp




//			pfactmp = calcpfac_gapex( gaplen2jbestkamo[j-1], gaplen1jbestkamo[j-1], j, i, i-*mpjpt, seq2[0], seq1[0], 0 ); // j-1 
			pfactmp = calcpfac_gapex_noidatend( gaplen2jbestkamo[j-1], gaplen1jbestkamo[j-1], 1, i, i-*mpjpt, seq2[0]+j, seq1[0], 0 ); // 2jbestkamo->half, 1jbestkamo->full
			pfac = pfactmp;
			m[j] += fpenalty * pfac;



			if( trywarp )
			{
				if( ( g=*prevwmrecordspt++ + fpenalty_shift ) > wm ) // naka ha osokute kamawanai
				{
//					fprintf( stderr, "WARP!!\n" );
					if( warpn && prevwarpi[j-1] == warpis[warpn-1] && prevwarpj[j-1] == warpjs[warpn-1] )
					{
						*ijppt = warpbase + warpn - 1;
					}
					else
					{
						*ijppt = warpbase + warpn;
						warpis = realloc( warpis, sizeof(int) * ( warpn+1 ) );
						warpjs = realloc( warpjs, sizeof(int) * ( warpn+1 ) );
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
					*warpipt  = *(warpipt-1);
					*warpjpt  = *(warpjpt-1);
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

			extendgaplencompactx( gaplen1jcurr[j], gaplen1, i );

			extendgaplencompactx( gaplen2jcurr[j], gaplen2+j, 0 );


			if( *ijppt < 0 )
			{
//				addnewgaplen( gaplen1jcurr[j], gaplen1jprev[j+*ijppt], gaplen1, lgth1, i, -*ijppt-1 );
//				addnewgaplen( gaplen2jcurr[j], gaplen2jprev[j+*ijppt], gaplen2, lgth2, -1, 0 );
//				reporterr( "copying gaplen1jcurr from gaplen1jbest, with a %d insertion\n", -*ijppt-1 ); 
				copygaplencompactx( gaplen1jcurr[j], gaplen1jprev[j+*ijppt], lgth1, i, -*ijppt-1, i, i ); // scope: i+*ijppt+1, i ?
//				reporterr( "copy end\n" ); 
//				copygaplenrestricted( gaplen2jcurr[j], gaplen2jprev[j+*ijppt], lgth2, -1, 0, j, j );
				copygaplencompactx( gaplen2jcurr[j], gaplen2jprev[j+*ijppt], lgth2, -1, 0, 0, -*ijppt ); // half! ryouho zureteru
			}
			else if( *ijppt > 0 )
			{
//				addnewgaplen( gaplen1jcurr[j], gaplen1jbest[j-1], gaplen1, lgth1, -1, 0 );
//				addnewgaplen( gaplen2jcurr[j], gaplen2jbest[j-1], gaplen2, lgth2, j, *ijppt-1 );
				copygaplencompactx( gaplen1jcurr[j], gaplen1jbest[j-1], lgth1, -1, 0, i, i );
//				copygaplenrestricted( gaplen2jcurr[j], gaplen2jbest[j-1], lgth2, j, *ijppt-1, j, j ); // j-*ijppt+1?
//				copygaplenrestricted_zurasu( gaplen2jcurr[j], gaplen2jbest[j-1], lgth2, 0, *ijppt-1, 0, 0, j, j ); // 2jcurr->half, but 2jbest->full, imanotokoro
				copygaplencompactx( gaplen2jcurr[j], gaplen2jbest[j-1], lgth2, 0, *ijppt-1, 0, 1 ); //ryouhou half

			}
			else
			{
//				addnewgaplen( gaplen1jcurr[j], gaplen1jprev[j-1], gaplen1, lgth1, -1, 0 );
//				addnewgaplen( gaplen2jcurr[j], gaplen2jprev[j-1], gaplen2, lgth2, -1, 0 );
				copygaplencompactx( gaplen1jcurr[j], gaplen1jprev[j-1], lgth1, -1, 0, i, i );
//				copygaplenrestricted( gaplen2jcurr[j], gaplen2jprev[j-1], lgth2, -1, 0, j, j );
				copygaplencompactx( gaplen2jcurr[j], gaplen2jprev[j-1], lgth2, -1, 0, 0, 1 ); // half
			}




			freegaplenpartly( gaplen1jcurr[j-1], i-3, i-2 ); // -1 dehanaku -2??
//			freegaplenpartly( gaplen2jcurr[j-1], j-3, j-2 ); // -1 dehanaku -2??
//			freegaplenpartly( gaplen2jcurr[j-1], j-3, j-2 ); // half!
			freegaplenpartly( gaplen1jbestkamo[j-1], i-3, i-2 ); // -1 dehanaku -2??
//			freegaplenpartly( gaplen2jbestkamo[j-1], j-3, j-2 ); // -1 dehanaku -2??
			freegaplenpartly( gaplen1jbest[j-1], i-3, i-2 ); // -1 dehanaku -2??
//			freegaplenpartly( gaplen2jbest[j-1], j-3, j-2 ); // -1 dehanaku -2??




			*curpt++ += wm;
			ijppt++;
			mjpt++;
			prept++;
			mpjpt++;
		}
		lastverticalw[i] = currentw[lgth2-1];

//		freegaplenpartly( gaplen1icurr[i-1], i-1, i-1 );
		freegaplenpartly( gaplen1icurr[i-1], 0, lgth1-i );
		freegaplenpartly( gaplen2icurr[i-1], 0, lgth2 );
//		freegaplenpartly( gaplen1ibestkamo[i-1], i-1, i-1 );
		freegaplenpartly( gaplen1ibestkamo[i-1], 0, lgth1-i );
		freegaplenpartly( gaplen2ibestkamo[i-1], 0, lgth2 );

		if( trywarp )
		{
			fltncpy( prevwmrecords, wmrecords, lastj );
			intncpy( prevwarpi, warpi, lastj );
			intncpy( prevwarpj, warpj, lastj );
		}
//if( i == 2 ) exit( 1 );
	}

	if( trywarp )
	{
//		fprintf( stderr, "wm = %f\n", wm );
//		fprintf( stderr, "warpn = %d\n", warpn );
		free( wmrecords );
		free( prevwmrecords );
		free( warpi );
		free( warpj );
		free( prevwarpi );
		free( prevwarpj );
	}


		
	/*
	fprintf( stderr, "\n" );
	for( i=0; i<icyc; i++ ) fprintf( stderr,"%s\n", seq1[i] );
	fprintf( stderr, "#####\n" );
	for( j=0; j<jcyc; j++ ) fprintf( stderr,"%s\n", seq2[j] );
	fprintf( stderr, "====>" );
	for( i=0; i<icyc; i++ ) strcpy( mseq1[i], seq1[i] );
	for( j=0; j<jcyc; j++ ) strcpy( mseq2[j], seq2[j] );
	*/
	if( constraint )
	{
		Atracking_localhom( impmatch, currentw, lastverticalw, seq1, seq2, mseq1, mseq2, ijp, icyc, jcyc, warpis, warpjs, warpbase );
	}
	else
		Atracking( currentw, lastverticalw, seq1, seq2, mseq1, mseq2, ijp, icyc, jcyc, tailgp, warpis, warpjs, warpbase );

	if( warpis ) free( warpis );
	if( warpjs ) free( warpjs );

//	fprintf( stderr, "### impmatch = %f\n", *impmatch );

	resultlen = strlen( mseq1[0] );
	if( alloclen < resultlen || resultlen > N )
	{
		fprintf( stderr, "alloclen=%d, resultlen=%d, N=%d\n", alloclen, resultlen, N );
		ErrorExit( "LENGTH OVER!\n" );
	}


	for( i=0; i<icyc; i++ ) strcpy( seq1[i], mseq1[i] );
	for( j=0; j<jcyc; j++ ) strcpy( seq2[j], mseq2[j] );

//	reporterr( "clearing\n" );
	cleargaplens( gaplens );



/* maikai free */


	fprintf( stderr, "wm = %f\n", wm - *impmatch);
	fprintf( stderr, "*impmatch = %f\n", *impmatch);

	int kenzan = 0;
	for( i=0; i<icyc; i++ ) for( j=0; j<jcyc; j++ )
	{
		kenzan += pairgapcount( mseq1[i], mseq2[j] );
	}


	reporterr( "kenzan = %d -> %f\n", kenzan, (double)kenzan /( icyc*jcyc ) );

	double pairscore, nogappairscore;
	char **pseq;
	pseq = AllocateCharMtx( 2, strlen( seq1[0] ) + 1 );
	pairscore = nogappairscore = 0.0;
	for( i=0; i<icyc; i++ ) for( j=0; j<jcyc; j++ )
	{
		strcpy( pseq[0], seq1[i] );
		strcpy( pseq[1], seq2[j] );
		commongappick( 2, pseq );
		pairscore += eff1[i] * eff2[j] * naivepairscore11_dynmtx( n_dynamicmtx, pseq[0], pseq[1], penalty );
		nogappairscore += eff1[i] * eff2[j] * naivepairscore11_dynmtx( n_dynamicmtx, pseq[0], pseq[1], 0 );
	}

	FreeCharMtx( pseq );
	reporterr( "pairscore = %f\n", (double)pairscore );
	reporterr( "pairscore-nogappairscore = %f\n", (double)(pairscore-nogappairscore) );
	reporterr( "pairscore-nogappairscore / penalty = %f\n", (double)(pairscore-nogappairscore)/(double)(fpenalty) );
	reporterr( "diff = %f\n\n", (pairscore - wm + *impmatch ) / fpenalty );

	if( ( !trywarp && fabs( pairscore - wm +*impmatch ) > 0.01 ) || PFACERROR ) // abs() -> fabs(), 2019/Jan/25
//	if( abs( pairscore - wm +*impmatch ) > 0.01 )
//	if( abs( pairscore - wm +*impmatch ) > 0.01 )
	{
		for( i=0; i<icyc; i++ )
			printf( ">group1\n%s\n", seq1[i] );
		for( j=0; j<jcyc; j++ )
			printf( ">group2\n%s\n", seq2[j] );
		exit( 1 );
	}



	return( wm );
}


double D__align_ls( double **n_dynamicmtx, char **seq1, char **seq2, double *eff1, double *eff2, int icyc, int jcyc, int alloclen, int constraint, double *impmatch, char *sgap1, char *sgap2, char *egap1, char *egap2, int *chudanpt, int chudanref, int *chudanres, int headgp, int tailgp )
{
	int v1, v2;
	double val;

	v1 = gapvariety( icyc, strlen( seq1[0] ), seq1 );
	v2 = gapvariety( jcyc, strlen( seq2[0] ), seq2 );

//	reporterr( "\nicyc,jcyc = %d,%d\n", icyc, jcyc );
	reporterr( " v1,v2 = %d,%d\n", v1, v2 );

	if( v1 >= v2 )
	{
		val = D__align( n_dynamicmtx, seq1, seq2, eff1, eff2, icyc, jcyc, alloclen, constraint, impmatch, sgap1, sgap2, egap1, egap2, chudanpt, chudanref, chudanres, headgp, tailgp );
	}
	else
	{
		val = D__align( n_dynamicmtx, seq2, seq1, eff2, eff1, jcyc, icyc, alloclen, constraint, impmatch, sgap2, sgap1, egap2, egap1, chudanpt, chudanref, chudanres, headgp, tailgp );
	}
	return val;
}





double D__align_variousdist( int **which, double ***matrices, double **n_dynamicmtx, char **seq1, char **seq2, double *eff1, double *eff2, double **eff1s, double **eff2s, int icyc, int jcyc, int alloclen, int constraint, double *impmatch, char *sgap1, char *sgap2, char *egap1, char *egap2, int *chudanpt, int chudanref, int *chudanres, int headgp, int tailgp )
/* score no keisan no sai motokaraaru gap no atukai ni mondai ga aru */
{

//	int k;
	register int i, j, c;
	int lasti, lastj;      /* outgap == 0 -> lgth1, outgap == 1 -> lgth1+1 */
	int lgth1, lgth2;
	int resultlen;
	double wm = 0.0;   /* int ?????? */
	double g;
	double *currentw, *previousw;
//	double fpenalty = (double)penalty;
	double *wtmp;
	int *ijppt;
	double *mjpt, *prept, *curpt;
	int *mpjpt;
	static TLS double mi, *m;
	static TLS int **ijp;
	static TLS int mpi, *mp;
	static TLS double *w1, *w2;
	static TLS double *match;
	static TLS double *initverticalw;    /* kufuu sureba iranai */
	static TLS double *lastverticalw;    /* kufuu sureba iranai */
	static TLS char **mseq1;
	static TLS char **mseq2;
	static TLS char **mseq;
	static TLS double ***cpmx1s;
	static TLS double ***cpmx2s;
	static TLS int ***intwork;
	static TLS double ***doublework;
	static TLS int orlgth1 = 0, orlgth2 = 0;
	static TLS Gaplen **gaplen1 = NULL; // NULL ga iru to omou.
	static TLS Gaplen **gaplen2 = NULL; // NULL ga iru to omou.
	static TLS Gaplen ***gaplen1jprev = NULL;
	static TLS Gaplen ***gaplen2jprev = NULL;
	static TLS Gaplen ***gaplen1jcurr = NULL;
	static TLS Gaplen ***gaplen2jcurr = NULL;
	static TLS Gaplen ***gaplen1icurr = NULL;
	static TLS Gaplen ***gaplen2icurr = NULL;
	static TLS Gaplen ***gaplen1jbestkamo = NULL;
	static TLS Gaplen ***gaplen2jbestkamo = NULL;
	static TLS Gaplen ***gaplen1ibestkamo = NULL;
	static TLS Gaplen ***gaplen2ibestkamo = NULL;
	static TLS Gaplen ***gaplen1jbest = NULL;
	static TLS Gaplen ***gaplen2jbest = NULL;
	double fpenalty = (double)penalty;
	double fpenalty_shift = (double)penalty_shift;
	static TLS Gaplen ****gaplens = NULL;

	Gaplen ***gaplentmp = NULL;
	int *warpis = NULL;
	int *warpjs = NULL;
	int *warpi = NULL;
	int *warpj = NULL;
	int *prevwarpi = NULL;
	int *prevwarpj = NULL;
	double *wmrecords = NULL;
	double *prevwmrecords = NULL;
	int warpn = 0;
	int warpbase;
	double curm = 0.0;
	double *wmrecordspt, *wmrecords1pt, *prevwmrecordspt;
	int *warpipt, *warpjpt;
	int k;
	double pfac, pfactmp;
	int newgaplen;
	int **masklist1 = NULL, **masklist2 = NULL;
	int *nmask;

//	for( i=0; i<icyc; i++ ) fprintf( stderr, "%s, %f\n", seq1[i], eff1[i] );
//	for( i=0; i<jcyc; i++ ) fprintf( stderr, "%s, %f\n", seq2[i], eff2[i] );

//	reporterr( "\nsizeof(gaplen) = %d\n", sizeof( Gaplen ) );
//	reporterr( "\nsizeof(int) = %d\n", sizeof( int ) );
//	reporterr( "\nsizeof(double) = %d\n", sizeof( double ) );
//	reporterr( "\nsizeof(double*) = %d\n", sizeof( double * ) );


	if( seq1 == NULL )
	{
		if( orlgth1 )
		{
//			fprintf( stderr, "## Freeing local arrays in D__align\n" );
			orlgth1 = 0;
			orlgth2 = 0;

			imp_match_init_strictD( NULL, 0, 0, 0, 0, NULL, NULL, NULL, NULL, NULL, NULL, NULL, NULL, 0, NULL, NULL, NULL, NULL, NULL, 0, 0 );

			free( mseq1 );
			free( mseq2 );
			FreeFloatVec( w1 );
			FreeFloatVec( w2 );
			FreeFloatVec( match );
			FreeFloatVec( initverticalw );
			FreeFloatVec( lastverticalw );

			FreeFloatVec( m );
			FreeIntVec( mp );

			FreeCharMtx( mseq );

			FreeFloatCub( cpmx1s );
			FreeFloatCub( cpmx2s );

			FreeFloatCub( doublework );
			FreeIntCub( intwork );



			free( gaplens );
			if( gaplen1ibestkamo ) FreeGaplenCub( gaplen1ibestkamo ); gaplen1ibestkamo = NULL;
			if( gaplen2ibestkamo ) FreeGaplenCub( gaplen2ibestkamo ); gaplen2ibestkamo = NULL;
			if( gaplen1icurr ) FreeGaplenCub( gaplen1icurr ); gaplen1icurr = NULL;
			if( gaplen2icurr ) FreeGaplenCub( gaplen2icurr ); gaplen2icurr = NULL;
   	                   
			if( gaplen1jprev ) FreeGaplenCub( gaplen1jprev ); gaplen1jprev = NULL;
			if( gaplen2jprev ) FreeGaplenCub( gaplen2jprev ); gaplen2jprev = NULL;
			if( gaplen1jcurr ) FreeGaplenCub( gaplen1jcurr ); gaplen1jcurr = NULL;
			if( gaplen2jcurr ) FreeGaplenCub( gaplen2jcurr ); gaplen2jcurr = NULL;
			if( gaplen1jbestkamo ) FreeGaplenCub( gaplen1jbestkamo ); gaplen1jbestkamo = NULL;
			if( gaplen2jbestkamo ) FreeGaplenCub( gaplen2jbestkamo ); gaplen2jbestkamo = NULL;
			if( gaplen1jbest ) FreeGaplenCub( gaplen1jbest ); gaplen1jbest = NULL;
			if( gaplen2jbest ) FreeGaplenCub( gaplen2jbest ); gaplen2jbest = NULL;
			if( gaplen1 ) FreeGaplenMtx( gaplen1, 1 ); gaplen1 = NULL;
			if( gaplen2 ) FreeGaplenMtx( gaplen2, 1 ); gaplen2 = NULL;

		}
		else
		{
//			fprintf( stderr, "## Not allocated\n" );
		}
		return( 0.0 );
	}


	masklist1 = AllocateIntMtx( maxdistclass, 0 );
	masklist2 = AllocateIntMtx( maxdistclass, 0 );
	nmask = calloc( maxdistclass, sizeof( int ) );

	for( c=0; c<maxdistclass; c++ )
	{
		for( i=0; i<icyc; i++ ) for( j=0; j<jcyc; j++ )
		{
			if( eff1s[c][i] * eff2s[c][j] != 0.0 )
			{
//				reporterr( "%d-%d, c=%d\n", i, j, c );
				if( c != which[i][j] )
				{
					masklist1[c] = realloc( masklist1[c], sizeof( int ) * nmask[c]+1 );
					masklist2[c] = realloc( masklist2[c], sizeof( int ) * nmask[c]+1 );

					masklist1[c][nmask[c]] = i;
					masklist2[c][nmask[c]] = j;
					nmask[c]++;
				}
			}
		}
	}
	for( c=0; c<maxdistclass; c++ ) if( nmask[c] ) break;
	if( c<maxdistclass ) reporterr( "Found a complex grouping. This step may be a bit slow.\n" );


	lgth1 = strlen( seq1[0] );
	lgth2 = strlen( seq2[0] );


	reporterr( "%d x %d sequences, len=%d, %d\n", icyc, jcyc, lgth1, lgth2 );


	if( lgth1 == 0 && lgth2 == 0 )
		return( 0.0 );

	if( lgth1 == 0 )
	{
		for( i=0; i<icyc; i++ )
		{
			j = lgth2;
			seq1[i][j] = 0;
			while( j ) seq1[i][--j] = *newgapstr;
//			fprintf( stderr, "seq1[i] = %s\n", seq1[i] );
		}
		return( 0.0 );
	}

	if( lgth2 == 0 )
	{
		for( i=0; i<jcyc; i++ )
		{
			j = lgth1;
			seq2[i][j] = 0;
			while( j ) seq2[i][--j] = *newgapstr;
//			fprintf( stderr, "seq2[i] = %s\n", seq2[i] );
		}
		return( 0.0 );
	}

	warpbase = lgth1 + lgth2;
	warpis = NULL;
	warpjs = NULL;
	warpn = 0;



	if( trywarp )
	{
//		reporterr( "Not supported yet!\n" );
//		exit( 1 );
//		fprintf( stderr, "IN D__align, penalty_shift = %d\n", penalty_shift );
		if( headgp == 0 || tailgp == 0 )
		{
			fprintf( stderr, "At present, headgp and tailgp must be 1 to allow shift.\n" );
			exit( 1 );
		}
		wmrecords = AllocateFloatVec( lgth2+1 );
		warpi = AllocateIntVec( lgth2+1 );
		warpj = AllocateIntVec( lgth2+1 );
		prevwmrecords = AllocateFloatVec( lgth2+1 );
		prevwarpi = AllocateIntVec( lgth2+1 );
		prevwarpj = AllocateIntVec( lgth2+1 );
		for( i=0; i<lgth2+1; i++ ) wmrecords[i] = 0.0;
		for( i=0; i<lgth2+1; i++ ) prevwmrecords[i] = 0.0;
		for( i=0; i<lgth2+1; i++ ) prevwarpi[i] = -warpbase;
		for( i=0; i<lgth2+1; i++ ) prevwarpj[i] = -warpbase;
		for( i=0; i<lgth2+1; i++ ) warpi[i] = -warpbase;
		for( i=0; i<lgth2+1; i++ ) warpj[i] = -warpbase;
	}


	if( orlgth1 == 0 )
	{
		mseq1 = AllocateCharMtx( njob, 0 );
		mseq2 = AllocateCharMtx( njob, 0 );
	}

	if( lgth1 > orlgth1 || lgth2 > orlgth2 )
	{
		int ll1, ll2;


		if( orlgth1 > 0 && orlgth2 > 0 )
		{
			FreeFloatVec( w1 );
			FreeFloatVec( w2 );
			FreeFloatVec( match );
			FreeFloatVec( initverticalw );
			FreeFloatVec( lastverticalw );

			FreeFloatVec( m );
			FreeIntVec( mp );

			FreeCharMtx( mseq );

			FreeFloatCub( cpmx1s );
			FreeFloatCub( cpmx2s );

			FreeFloatCub( doublework );
			FreeIntCub( intwork );


			free( gaplens );

			if( gaplen1ibestkamo ) FreeGaplenCub( gaplen1ibestkamo ); gaplen1ibestkamo = NULL;
			if( gaplen2ibestkamo ) FreeGaplenCub( gaplen2ibestkamo ); gaplen2ibestkamo = NULL;
			if( gaplen1icurr ) FreeGaplenCub( gaplen1icurr ); gaplen1icurr = NULL;
			if( gaplen2icurr ) FreeGaplenCub( gaplen2icurr ); gaplen2icurr = NULL;
   	                   
			if( gaplen1jcurr ) FreeGaplenCub( gaplen1jcurr ); gaplen1jcurr = NULL;
			if( gaplen1jprev ) FreeGaplenCub( gaplen1jprev ); gaplen1jprev = NULL;
			if( gaplen2jcurr ) FreeGaplenCub( gaplen2jcurr ); gaplen2jcurr = NULL;
			if( gaplen2jprev ) FreeGaplenCub( gaplen2jprev ); gaplen2jprev = NULL;
			if( gaplen1jbestkamo ) FreeGaplenCub( gaplen1jbestkamo ); gaplen1jbestkamo = NULL;
			if( gaplen2jbestkamo ) FreeGaplenCub( gaplen2jbestkamo ); gaplen2jbestkamo = NULL;
			if( gaplen1jbest ) FreeGaplenCub( gaplen1jbest ); gaplen1jbest = NULL;
			if( gaplen2jbest ) FreeGaplenCub( gaplen2jbest ); gaplen2jbest = NULL;
			if( gaplen1 ) FreeGaplenMtx( gaplen1, 1 ); gaplen1 = NULL;
			if( gaplen2 ) FreeGaplenMtx( gaplen2, 1 ); gaplen2 = NULL;

		}

		ll1 = MAX( (int)(1.3*lgth1), orlgth1 ) + 100;
		ll2 = MAX( (int)(1.3*lgth2), orlgth2 ) + 100;


		w1 = AllocateFloatVec( ll2+2 );
		w2 = AllocateFloatVec( ll2+2 );
		match = AllocateFloatVec( ll2+2 );

		initverticalw = AllocateFloatVec( ll1+2 );
		lastverticalw = AllocateFloatVec( ll1+2 );

		m = AllocateFloatVec( ll2+2 );
		mp = AllocateIntVec( ll2+2 );

		mseq = AllocateCharMtx( njob, ll1+ll2 );

		cpmx1s = AllocateFloatCub( maxdistclass, nalphabets, ll1+2 );
		cpmx2s = AllocateFloatCub( maxdistclass, nalphabets, ll2+2 );

		doublework = AllocateFloatCub( maxdistclass, MAX( ll1, ll2 )+2, nalphabets ); 
		intwork = AllocateIntCub( maxdistclass, MAX( ll1, ll2 )+2, nalphabets+1 ); 


		orlgth1 = ll1 - 100;
		orlgth2 = ll2 - 100;


//		reporterr( "Allocating gaplen1 and gaplen2\n" );
		gaplen1 = (Gaplen ** )calloc( ll1+2, sizeof( Gaplen * ) );
		gaplen1[ll1+1] = (Gaplen *)1;
		gaplen2 = (Gaplen ** )calloc( ll2+2, sizeof( Gaplen * ) );
		gaplen2[ll2+1] = (Gaplen *)1;


//		reporterr( "Allocating gaplen*\n" );
		gaplen1ibestkamo = (Gaplen ***)calloc( (ll1+2), sizeof( Gaplen **) );
		gaplen2ibestkamo = (Gaplen ***)calloc( (ll1+2), sizeof( Gaplen **) );
		gaplen1icurr = (Gaplen ***)calloc( (ll1+2), sizeof( Gaplen **) );
		gaplen2icurr = (Gaplen ***)calloc( (ll1+2), sizeof( Gaplen **) );
		gaplen1jbestkamo = (Gaplen ***)calloc( (ll2+2), sizeof( Gaplen **) );
		gaplen2jbestkamo = (Gaplen ***)calloc( (ll2+2), sizeof( Gaplen **) );
		gaplen1jbest = (Gaplen ***)calloc( (ll2+2), sizeof( Gaplen **) );
		gaplen2jbest = (Gaplen ***)calloc( (ll2+2), sizeof( Gaplen **) );
		gaplen1jcurr = (Gaplen ***)calloc( (ll2+2), sizeof( Gaplen **) );
		gaplen2jcurr = (Gaplen ***)calloc( (ll2+2), sizeof( Gaplen **) );
		gaplen1jprev = (Gaplen ***)calloc( (ll2+2), sizeof( Gaplen **) );
		gaplen2jprev = (Gaplen ***)calloc( (ll2+2), sizeof( Gaplen **) );

		gaplens = calloc( sizeof( Gaplen ***), 12 );
		gaplens[0] = gaplen1ibestkamo;
		gaplens[1] = gaplen2ibestkamo;
		gaplens[2] = gaplen1icurr;
		gaplens[3] = gaplen2icurr;
		gaplens[4] = gaplen1jbestkamo;
		gaplens[5] = gaplen2jbestkamo;
		gaplens[6] = gaplen1jbest;
		gaplens[7] = gaplen2jbest;
		gaplens[8] = gaplen1jcurr;
		gaplens[9] = gaplen2jcurr;
		gaplens[10] = gaplen1jprev;
		gaplens[11] = gaplen2jprev;
//		reporterr( "Allocation end\n" );
	}

	{
		int ll1 = lgth1;
		int ll2 = lgth2;

//		reporterr( "Allocating gaplen*i\n" );
		for(i=0; i<ll1+1; i++ ) 
		{
			gaplen1ibestkamo[i] = (Gaplen **)calloc( ll1+2-i, sizeof( Gaplen * ) );
			for( k=0; k<ll1+1-i; k++ ) gaplen1ibestkamo[i][k] = NULL;
			gaplen1ibestkamo[i][k] = (Gaplen *)1;

			gaplen2ibestkamo[i] = (Gaplen **)calloc( ll2+2, sizeof( Gaplen * ) );
			for( k=0; k<ll2+1; k++ ) gaplen2ibestkamo[i][k] = NULL;
			gaplen2ibestkamo[i][k] = (Gaplen *)1;

			gaplen1icurr[i] = (Gaplen **)calloc( ll1+2-i, sizeof( Gaplen * ) );
			for( k=0; k<ll1+1-i; k++ ) gaplen1icurr[i][k] = NULL;
			gaplen1icurr[i][k] = (Gaplen *)1;

			gaplen2icurr[i] = (Gaplen **)calloc( ll2+2, sizeof( Gaplen * ) );
			for( k=0; k<ll2+1; k++ ) gaplen2icurr[i][k] = NULL;
			gaplen2icurr[i][k] = (Gaplen *)1;
		}
		gaplen1ibestkamo[ll1+1] = NULL;
		gaplen2ibestkamo[ll1+1] = NULL;
		gaplen1icurr[ll1+1] = NULL;
		gaplen2icurr[ll1+1] = NULL;
	
//		reporterr( "Allocating gaplen*j\n" );
		for(i=0; i<ll2+1; i++ ) 
		{
			gaplen1jbestkamo[i] = (Gaplen **)calloc( ll1+2, sizeof( Gaplen * ) );
			for( k=0; k<ll1+1; k++ ) gaplen1jbestkamo[i][k] = NULL;
			gaplen1jbestkamo[i][k] = (Gaplen *)1;

			gaplen2jbestkamo[i] = (Gaplen **)calloc( ll2+2-i, sizeof( Gaplen * ) );
			for( k=0; k<ll2+1-i; k++ ) gaplen2jbestkamo[i][k] = NULL;
			gaplen2jbestkamo[i][k] = (Gaplen *)1;

			gaplen1jbest[i] = (Gaplen **)calloc( ll1+2, sizeof( Gaplen * ) );
			for( k=0; k<ll1+1; k++ ) gaplen1jbest[i][k] = NULL;
			gaplen1jbest[i][k] = (Gaplen *)1;

			gaplen2jbest[i] = (Gaplen **)calloc( ll2+2-i, sizeof( Gaplen * ) );
			for( k=0; k<ll2+1-i; k++ ) gaplen2jbest[i][k] = NULL;
			gaplen2jbest[i][k] = (Gaplen *)1;

			gaplen1jcurr[i] = (Gaplen **)calloc( ll1+2, sizeof( Gaplen * ) );
			for( k=0; k<ll1+1; k++ ) gaplen1jcurr[i][k] = NULL;
			gaplen1jcurr[i][k] = (Gaplen *)1;

			gaplen2jcurr[i] = (Gaplen **)calloc( ll2+2-i, sizeof( Gaplen * ) );
			for( k=0; k<ll2+1-i; k++ ) gaplen2jcurr[i][k] = NULL;
			gaplen2jcurr[i][k] = (Gaplen *)1;

			gaplen1jprev[i] = (Gaplen **)calloc( ll1+2, sizeof( Gaplen * ) );
			for( k=0; k<ll1+1; k++ ) gaplen1jprev[i][k] = NULL;
			gaplen1jprev[i][k] = (Gaplen *)1;

			gaplen2jprev[i] = (Gaplen **)calloc( ll2+2-i, sizeof( Gaplen * ) );
			for( k=0; k<ll2+1-i; k++ ) gaplen2jprev[i][k] = NULL;
			gaplen2jprev[i][k] = (Gaplen *)1;

		}
		gaplen1jbestkamo[ll2+1] = NULL;
		gaplen2jbestkamo[ll2+1] = NULL;
		gaplen1jbest[ll2+1] = NULL;
		gaplen2jbest[ll2+1] = NULL;
		gaplen1jcurr[ll2+1] = NULL;
		gaplen2jcurr[ll2+1] = NULL;
		gaplen1jprev[ll2+1] = NULL;
		gaplen2jprev[ll2+1] = NULL;
	}





/* maikai allocate */


	for( i=0; i<icyc; i++ )
	{
		mseq1[i] = mseq[i];
		seq1[i][lgth1] = 0;
	}
	for( j=0; j<jcyc; j++ )
	{
		mseq2[j] = mseq[icyc+j];
		seq2[j][lgth2] = 0;
	}


	if( orlgth1 > commonAlloc1 || orlgth2 > commonAlloc2 )
	{
		int ll1, ll2;

		if( commonAlloc1 && commonAlloc2 )
		{
			FreeIntMtx( commonIP );
		}

		ll1 = MAX( orlgth1, commonAlloc1 );
		ll2 = MAX( orlgth2, commonAlloc2 );


		commonIP = AllocateIntMtx( ll1+10, ll2+10 );


		commonAlloc1 = ll1;
		commonAlloc2 = ll2;
	}
	ijp = commonIP;



//	cpmx_calc_new( seq1, cpmx1, eff1, lgth1, icyc );
//	cpmx_calc_new( seq2, cpmx2, eff2, lgth2, jcyc );
	for( c=0; c<maxdistclass; c++ )
	{
		cpmx_calc_new( seq1, cpmx1s[c], eff1s[c], lgth1, icyc );
		cpmx_calc_new( seq2, cpmx2s[c], eff2s[c], lgth2, jcyc );
	}


//	reporterr( "Counting gaplen\n" );
	gaplencount( icyc, lgth1, gaplen1, seq1, eff1 );
	gaplencount( jcyc, lgth2, gaplen2, seq2, eff2 );
//	reporterr( "done.\n" );


	for( i=0; i<lgth1+1; i++ ) for( j=0; j<lgth2+1; j++ )
	{
	}





	for( i=0; i<1; i++ )
	{
//		duplicategaplencompactx( gaplen1icurr[i], gaplen1, lgth1, i-0, lgth1 ); //originally, 0, lgth1
//
//		duplicategaplencompactx( gaplen1icurr[i], gaplen1+i, lgth1-i, 0, lgth1-i ); // half
		duplicategaplencompactx( gaplen1icurr[i], gaplen1+i, lgth1-i, 0, 1 ); //  0, 1  hitsuyou


//		duplicategaplencompactx( gaplen2icurr[i], gaplen2, lgth2, 0, lgth2 ); // ichiou zenbu
		duplicategaplencompactx( gaplen2icurr[i], gaplen2, lgth2, 0, 0 );


		copygaplencompactx( gaplen2icurr[i], gaplen2, lgth2, 0, i, 0, 0 ); // -> zurasu -> error?


//		duplicategaplencompactx( gaplen1ibestkamo[i], gaplen1, lgth1, 0, 1 );
//		duplicategaplencompactx( gaplen1ibestkamo[i], gaplen1+i, lgth1-i, 0, 1 ); // half
		duplicategaplencompactx( gaplen1ibestkamo[i], gaplen1+i, lgth1-i, 0, 0 ); // half
//		duplicategaplencompactx( gaplen2ibestkamo[i], gaplen2, lgth2, 0, lgth2 );
		duplicategaplencompactx( gaplen2ibestkamo[i], gaplen2, lgth2, 0, 0 );
//		copygaplenrestricted( gaplen2ibestkamo[i], gaplen2, lgth2, 0, i, 0, 0 ); // -> zurasu -> error?
//		copygaplenrestricted_zurasu( gaplen2ibestkamo[i], gaplen2, lgth2, 0, i, 0, lgth2, 0, lgth2 ); // -> zurasu -> error?
		copygaplencompactx( gaplen2ibestkamo[i], gaplen2, lgth2, 0, i, 0, 0 ); // -> zurasu -> error?
	}

//	reporterr( "Duplicating gaplen*j*curr \n" );
//	int nduplicated = 0;
	for( j=0; j<lgth2+1; j++ )
//	for( j=0; j<1; j++ )
	{

//		reporterr( "1jcurr?\n" );
//		duplicategaplencompactx( gaplen1jcurr[j], gaplen1, lgth1, 0, lgth1 ); // test
		duplicategaplencompactx( gaplen1jcurr[j], gaplen1, lgth1, 0, 0 ); // dame?
//		reporterr( "done\n" );
//		duplicategaplencompactx( gaplen1jcurr[j], gaplen1, lgth1, 0, 0 ); //test

//		duplicategaplencompactx( gaplen2jcurr[j], gaplen2, lgth2, j-0, lgth2 ); // full
//		duplicategaplencompactx( gaplen2jcurr[j], gaplen2+j, lgth2-j, 0, lgth2-j ); //half! KOKO????
//reporterr( "starting suspicious duplication\n" );
		duplicategaplencompactx( gaplen2jcurr[j], gaplen2+j, lgth2-j, 0, 0 ); //half!
//reporterr( "starting suspicious copy\n" );
		copygaplencompactx( gaplen1jcurr[j], gaplen1, lgth1, 0, j, 0, 0 ); // TEST
//reporterr( "finished\n" );

//		reporterr( "Checking gaplen1jcurr[%d]\n", j );
//		checkgaplen( gaplen1jcurr[j], 100 );
//		reporterr( "Checking gaplen2jcurr[%d]\n", j );
//		checkgaplen( gaplen2jcurr[j], 100 );
	}

//	reporterr( "nduplicated (corrected) = %d\n", nduplicated );

//	reporterr( "Duplicating gaplen*j*prev \n\n" );
	for( j=0; j<lgth2+1; j++ ) // allocate nominotame, atode uwagaki
	{
//		duplicategaplencompactx( gaplen1jprev[j], gaplen1, lgth1, 0, lgth1 );
		duplicategaplencompactx( gaplen1jprev[j], gaplen1, lgth1, 0, 0 ); // TEST
//		duplicategaplencompactx( gaplen2jprev[j], gaplen2, lgth2, j-0, lgth2 ); // originally, 0,lgth2
//		duplicategaplencompactx( gaplen2jprev[j], gaplen2+j, lgth2-j, 0, lgth2-j ); // half
		duplicategaplencompactx( gaplen2jprev[j], gaplen2+j, lgth2-j, 0, 0 ); // half


		copygaplencompactx( gaplen1jprev[j], gaplen1, lgth1, 0, j, 0, 0 ); // wasuretetakamo


	}


//	reporterr( "Duplicating gaplen*j*best \n\n" );

	for( j=0; j<lgth2+1; j++ )
//	for( j=0; j<1; j++ )
	{
//		duplicategaplencompactx( gaplen1jbestkamo[j], gaplen1, lgth1, 0, lgth1 ); // KOKO
//		duplicategaplencompactx( gaplen1jbestkamo[j], gaplen1, lgth1, 0, 0 ); // test
//		duplicategaplencompactx( gaplen1jbestkamo[j], gaplen1, lgth1, 0, 1 );
		duplicategaplencompactx( gaplen1jbestkamo[j], gaplen1, lgth1, 0, 0 );


//		duplicategaplencompactx( gaplen1jbestkamo[j], gaplen1, lgth1, 0, 1 );
//		duplicategaplencompactx( gaplen2jbestkamo[j], gaplen2, lgth2, j-0, j+1 ); // originally, 0, j+1
		duplicategaplencompactx( gaplen2jbestkamo[j], gaplen2+j, lgth2-j, 0, 1 ); // half!
		copygaplencompactx( gaplen1jbestkamo[j], gaplen1, lgth1, 0, j, 0, 0 ); // TEST

//		duplicategaplencompactx( gaplen1jbest[j], gaplen1, lgth1, 0, lgth1 ); // KOKO
		duplicategaplencompactx( gaplen1jbest[j], gaplen1, lgth1, 0, 0 ); // test
//		duplicategaplencompactx( gaplen2jbest[j], gaplen2, lgth2,j-0, j+1 ); // originally, 0,j+1
		duplicategaplencompactx( gaplen2jbest[j], gaplen2+j, lgth2-j, 0, 1 ); // half!
		copygaplencompactx( gaplen1jbest[j], gaplen1, lgth1, 0, j, 0, 0 ); // TEST


	}

//	reporterr( "Duplication end\n" );






//	showgaplen( gaplen1jcurr[50], lgth2 );

	currentw = w1;
	previousw = w2;

//	match_calc( n_dynamicmtx, initverticalw, cpmx2, cpmx1, 0, lgth1, doublework, intwork, 1 );
	fillzero( initverticalw, lgth1 );
	for( c=0; c<maxdistclass; c++ )
	{
//		fprintf( stderr, "c=%d matrices[c][W][W] = %f\n", c, matrices[c][amino_n['W']][amino_n['W']] );
//		for( i=0; i<lgth1; i++ ) fprintf( stderr, "seq1[i] = %c, cpmx1s[c][3][%d] = %f\n", seq1[0][i], i, cpmx1s[c][3][i] );
//		for( i=0; i<lgth2; i++ ) fprintf( stderr, "seq2[i] = %c, cpmx2s[c][3][%d] = %f\n", seq2[0][i], i, cpmx2s[c][3][i] );
		match_calc_add( matrices[c], initverticalw, cpmx2s[c], cpmx1s[c], 0, lgth1, doublework[c], intwork[c], 1 );
//		for( i=0; i<lgth1; i++ ) fprintf( stderr, "c=%d, %d - %f\n", c, i, initverticalw[i] );

		if( nmask[c] ) match_calc_del( which, matrices, initverticalw, jcyc, seq2, eff2, icyc, seq1, eff1, 0, lgth1, c, nmask[c], masklist2[c], masklist1[c] );
	}
//	reporterr( "initverticalw = \n" );
//	for( i=0; i<lgth1; i++ ) fprintf( stderr, "%d - %f\n", i, initverticalw[i] );


	if( constraint )
		imp_match_out_vead_tate( initverticalw, 0, lgth1 ); // 060306

//	match_calc( n_dynamicmtx, currentw, cpmx1, cpmx2, 0, lgth2, doublework, intwork, 1 );
	fillzero( currentw, lgth2 );
	for( c=0; c<maxdistclass; c++ )
	{
		match_calc_add( matrices[c], currentw, cpmx1s[c], cpmx2s[c], 0, lgth2, doublework[c], intwork[c], 1 );
		if( nmask[c] ) match_calc_del( which, matrices, currentw, icyc, seq1, eff1, jcyc, seq2, eff2, 0, lgth2, c, nmask[c], masklist1[c], masklist2[c] );
	}
//	reporterr( "currentw = \n" );
//	for( i=0; i<lgth2; i++ ) fprintf( stderr, "%d - %f\n", i, currentw[i] );





//	exit( 1 );


	if( constraint )
		imp_match_out_vead( currentw, 0, lgth2 ); // 060306

	for( j=1; j<lgth2+1; j++ )
	{
		pfac = calcpfac_gap_noidatend( gaplen1, gaplen2, j, 0, j, seq1[0], seq2[0], 0 ); 
//		reporterr( "computing initial end gap penalty for %c-%c, i=0, j=%d, pfac=%f\n", seq1[0][0], seq2[0][j], j, pfac );
//		reporterr( "%c-%c, i=0, j=%d, currentw[j]=%f -> ", seq1[0][0], seq2[0][j], j, currentw[j] );
		currentw[j] += fpenalty * pfac; // tekitou
//		reporterr( " %f\n", currentw[j] );
	}
	for( i=1; i<lgth1+1; i++ )
	{
		pfac = calcpfac_gap_noidatend( gaplen2, gaplen1, i, 0, i, seq2[0], seq1[0], 0 );
//		reporterr( "computing initial end gap penalty for %c-%c, i=%d, j=0, pfac=%f\n", seq1[0][i], seq2[0][0], i, pfac );
		initverticalw[i] += fpenalty * pfac; // tekitou
	}



	for( j=1; j<lgth2+1; ++j ) 
	{


		pfac = calcpfac_gapex_noidatend( gaplen2, gaplen1, j, 1, j, seq2[0], seq1[0], 1 );
		m[j] = currentw[j-1] + fpenalty * pfac; 
		mp[j] = 0;
	}
	if( lgth2 == 0 )
		lastverticalw[0] = 0.0; // Falign kara yobaretatoki kounarukanousei ari
	else
		lastverticalw[0] = currentw[lgth2-1];

	if( tailgp ) lasti = lgth1+1; else lasti = lgth1;
	lastj = lgth2+1;


	for( i=1; i<lasti; i++ )
	{
//		reporterr( "i = %d\n", i );

//		reporterr( "err1? i=%d/%d\n", i, lgth1 );


		wtmp = previousw; 
		previousw = currentw;
		currentw = wtmp;

		previousw[0] = initverticalw[i-1];

		gaplentmp = gaplen1jprev;
		gaplen1jprev = gaplen1jcurr;
		gaplen1jcurr = gaplentmp;

		gaplentmp = gaplen2jprev;
		gaplen2jprev = gaplen2jcurr;
		gaplen2jcurr = gaplentmp;


//		reporterr( "err2? i=%d/%d\n", i, lgth1 );

//		duplicategaplencompactx( gaplen1icurr[i], gaplen1, lgth1, i, i+1 ); //originally 0, i+1
//		reporterr( "gaplen+0=\n");
//		showgaplen( gaplen1, 10 );
//		reporterr( "i=%d, lgth1=%d, lgth1-i=%d, gaplen+i-1=\n", i, lgth1, lgth1-i );
//		showgaplen( gaplen1+i-1, 100 );
		duplicategaplencompactx( gaplen1icurr[i], gaplen1+i, lgth1-i, 0, 1 ); // half!!
//		duplicategaplencompactx( gaplen2icurr[i], gaplen2, lgth2, 0, lgth2 ); // KOKO
		duplicategaplencompactx( gaplen2icurr[i], gaplen2, lgth2, 0, 0 ); // test
		copygaplencompactx( gaplen2icurr[i], gaplen2, lgth2, 0, i, 0, 0 ); // IRU? TEST



//		duplicategaplencompactx( gaplen1ibestkamo[i], gaplen1, lgth1, i, i+1 ); //originally 0, i+1
		duplicategaplencompactx( gaplen1ibestkamo[i], gaplen1+i, lgth1-i, 0, 1 ); //half
//		duplicategaplencompactx( gaplen2ibestkamo[i], gaplen2, lgth2, 0, lgth2 ); // ORIGINALLY, 0, lgth2
		duplicategaplencompactx( gaplen2ibestkamo[i], gaplen2, lgth2, 0, 0 ); // ORIGINALLY, 0, lgth2
//		copygaplenrestricted( gaplen2ibestkamo[i], gaplen2, lgth2, 0, i, lgth2, 0, 0 ); // IRU? // TEST
		copygaplencompactx( gaplen2ibestkamo[i], gaplen2, lgth2, 0, i, 0, 0 ); // IRU? // TEST

		extendgaplencompactx( gaplen1jprev[0], gaplen1, i ); // ???


//		addnewgaplen( gaplen1jprev[0], gaplen1icurr[i-1], gaplen1, lgth1, -1, 0 );
//		addnewgaplen( gaplen2jprev[0], gaplen2icurr[i-1], gaplen2, lgth2, -1, 0 );
//		copygaplenrestricted( gaplen1jprev[0], gaplen1icurr[i-1], lgth1, -1, 0, i, i ); // i-1, i da to omou.
		copygaplencompactx( gaplen1jprev[0], gaplen1icurr[i-1], lgth1-i, -1, 0, i, 1 ); // half? lgth1-i?
//		copygaplenrestricted( gaplen2jprev[0], gaplen2icurr[i-1], lgth2, -1, 0, 0, 0 );
		copygaplencompactx( gaplen2jprev[0], gaplen2icurr[i-1], lgth2-j, -1, 0, 0, 0 ); // half?? lgth2-j?


//		match_calc( n_dynamicmtx, currentw, cpmx1, cpmx2, i, lgth2, doublework, intwork, 0 );
		fillzero( currentw, lgth2 );
		for( c=0; c<maxdistclass; c++ )
		{
			match_calc_add( matrices[c], currentw, cpmx1s[c], cpmx2s[c], i, lgth2, doublework[c], intwork[c], 0 );
			if( nmask[c] ) match_calc_del( which, matrices, currentw, icyc, seq1, eff1, jcyc, seq2, eff2, i, lgth2, c, nmask[c], masklist1[c], masklist2[c] );
		}


		if( constraint )
		{
//			fprintf( stderr, "Calling imp_match_calc (o) lgth = %d, i = %d\n", lgth1, i );
			imp_match_out_vead( currentw, i, lgth2 );
		}
		currentw[0] = initverticalw[i];

	
//		mi = previousw[0] + ogcp2[1]; mpi = 0;





		pfac = calcpfac_gapex_noidatend( gaplen1, gaplen2, i, 1, i, seq1[0], seq2[0], 1 );
		mi = previousw[0] + fpenalty * pfac; 
		mpi=0;
		ijppt = ijp[i] + 1;
		mjpt = m + 1;
		prept = previousw;
		curpt = currentw + 1;
		mpjpt = mp + 1;

	
		if( trywarp )
		{
			prevwmrecordspt = prevwmrecords;
			wmrecordspt = wmrecords+1;
			wmrecords1pt = wmrecords;
			warpipt = warpi + 1;
			warpjpt = warpj + 1;
		}




//		reporterr( "\n\ni=%d, %c\n", i, seq1[0][i] );
		for( j=1; j<lastj; j++ )
		{



// Hitsuyou na bun dake tsuika

//			reporterr( "extending gaplen1icurr\n" );
			extendgaplencompactx( gaplen1icurr[i-1], gaplen1+i-1, 1 ); // iruhazu
//			reporterr( "extending gaplen2icurr\n" );
			extendgaplencompactx( gaplen2icurr[i-1], gaplen2, j ); // iruhazu
//			reporterr( "extending gaplen1jprev[j-1], j-1=%d\n", j-1 );
			extendgaplencompactx( gaplen1jprev[j-1], gaplen1, i );
//			reporterr( "extending gaplen1jcurr, j-1=%d\n", j-1 );
			extendgaplencompactx( gaplen1jcurr[j-1], gaplen1, i );
//			reporterr( "extending gaplen2jprev\n" );
			extendgaplencompactx( gaplen2jprev[j-1], gaplen2+j-1, 1 );
//			reporterr( "extending gaplen2jcurr\n" );
			extendgaplencompactx( gaplen2jcurr[j-1], gaplen2+j-1, 1 );
//			reporterr( "extending gaplen1jbest[j-1]\n" );
			extendgaplencompactx( gaplen1jbest[j-1], gaplen1, i );
//			reporterr( "extending gaplen1jbestkamo[j-1]\n" );
			extendgaplencompactx( gaplen1jbestkamo[j-1], gaplen1, i );
//			reporterr( "extending gaplen1jprev[mpi], j-1=%d\n", j-1 );
			extendgaplencompactx( gaplen1jprev[mpi], gaplen1, i ); // full
//			reporterr( "extending gaplen2jprev[mpi]\n" );
			extendgaplencompactx( gaplen2jprev[mpi], gaplen2+mpi, j-mpi ); // half
//			reporterr( "extending gaplen1ibestkamo[i-1]\n" );
			extendgaplencompactx( gaplen1ibestkamo[i-1], gaplen1+i-1, 1 );
//			reporterr( "extending gaplen2ibestkamo[i-1]\n" );
			extendgaplencompactx( gaplen2ibestkamo[i-1], gaplen2, j );






//			pfac = calcpfac( gaplen1jprev[j-1], gaplen2jprev[j-1], i, j, seq1[0], seq2[0] );
//reporterr( "#### COMPACT, i,j=%d,%d\n", i, j );
			pfac = calcpfacnoidatend( gaplen1jprev[j-1], gaplen2jprev[j-1], i, 1, seq1[0], seq2[0]+j, one ); // 1j->full, 2j->half
//if( i==50 && j==135 ) exit( 1 );


//			reporterr( "i,j=%d,%d, *prept = %f\n", i, j, *prept );

			wm = *prept + fpenalty * pfac;
			*ijppt = 0;


			newgaplen = j-mpi-1;


//if( i == 53 && j == 93 ) exit( 1 );




//			pfac = calcpfac_gap_incomplete( gaplen1ibestkamo[i-1], gaplen2ibestkamo[i-1], newgaplen, i, j, seq1[0], seq2[0], 0 ); // i-1
			pfac = calcpfac_gap_noidatend( gaplen1ibestkamo[i-1], gaplen2ibestkamo[i-1], newgaplen, 1, j, seq1[0]+i-1, seq2[0], 0 ); // i-1




			if( (g=mi+fpenalty*pfac) > wm )
			{
				wm = g;
				*ijppt = -( j - mpi );
			}


//			if( (g=*mjpt+ fgcp1va* *gf2pt) > wm )

//			sfac = 0.0;



//			if( (g=*prept + fpenalty * sfac ) >= mi )
			if( (g=*prept ) >= mi )
			{
//				mpibk = mpi;
//				mi = g - fpenalty * sfac;
				mi = g;
				mpi = j-1;

//				freegaplenpartly( gaplen1ibestkamo[i-1], 0, i-1 );
				freegaplenpartly( gaplen2ibestkamo[i-1], j-3, j-2 );
//				freegaplenpartly( gaplen1jprev[mpibk], 0, lgth2 ); // full
//				freegaplenpartly( gaplen2jprev[mpibk], 0, lgth2-mpibk ); // half
//				if( gaplen1jprev[mpibk] ) FreeGaplenMtx( gaplen1jprev[mpibk], 0 );
//				gaplen1jprev[mpibk] = NULL;
//				if( gaplen2jprev[mpibk] ) FreeGaplenMtx( gaplen2jprev[mpibk], 0 );
//				gaplen2jprev[mpibk] = NULL;


//				addnewgaplen( gaplen1ibestkamo[i-1], gaplen1jprev[j-1], gaplen1, lgth1, -1, 0 );
//				addnewgaplen( gaplen2ibestkamo[i-1], gaplen2jprev[j-1], gaplen2, lgth2, -1, 0 );
//				copygaplenrestricted( gaplen1ibestkamo[i-1], gaplen1jprev[j-1], lgth1, -1, 0, i, i ); // i-1, i
				copygaplencompactx( gaplen1ibestkamo[i-1], gaplen1jprev[j-1], lgth1, -1, 0, 1, i ); // half
//				copygaplenrestricted( gaplen2ibestkamo[i-1], gaplen2jprev[j-1], lgth2, -1, 0, j, j ); // mpi, j
				copygaplencompactx( gaplen2ibestkamo[i-1], gaplen2jprev[j-1], lgth2, -1, 0, j, 1 ); //half


			}






//			reporterr( "g=%f, *prept=%f, mi=%f\n", g, *prept, mi );




//			pfac = calcpfac_gapex( gaplen1ibestkamo[i-1], gaplen2ibestkamo[i-1], i, j, j-mpi, seq1[0], seq2[0], 1 ); // i-1 
			pfac = calcpfac_gapex_noidatend( gaplen1ibestkamo[i-1], gaplen2ibestkamo[i-1], 1, j, j-mpi, seq1[0]+i, seq2[0], 1 ); // 1ibest->half, 2ibest->full







//			reporterr( "mi = %f -> ", mi );
			mi += fpenalty * pfac;
//			reporterr( "mi = %f\n", mi );


//			reporterr( "using %d-%d, %d, %d\n", *mpjpt, j-1, i, j );
			newgaplen = i-*mpjpt-1;
//			pfac = calcpfac_gap_incomplete( gaplen2jbestkamo[j-1], gaplen1jbestkamo[j-1], newgaplen, j, i, seq2[0], seq1[0], 0 ); // j-1 deha???


			pfac = calcpfac_gap_noidatend( gaplen2jbestkamo[j-1], gaplen1jbestkamo[j-1], newgaplen, 1, i, seq2[0]+j-1, seq1[0], 1 ); // 2jbestkamo->half, 1jbestkamo->full

			if( (g=*mjpt + fpenalty*pfac) > wm )
			{
				wm = g;
				*ijppt = +( i - *mpjpt );


				freegaplenpartly( gaplen1jbest[j-1], i-3, i-2 );
//				freegaplenpartly( gaplen2jbest[j-1], j-3, j-2 );


//				addnewgaplen( gaplen1jbest[j-1], gaplen1jbestkamo[j-1], gaplen1, lgth1, -1, 0 );
//				addnewgaplen( gaplen2jbest[j-1], gaplen2jbestkamo[j-1], gaplen2, lgth2, -1, 0 );
				copygaplencompactx( gaplen1jbest[j-1], gaplen1jbestkamo[j-1], lgth1, -1, 0, i, i );// *mpjpt, i
//				copygaplenrestricted( gaplen2jbest[j-1], gaplen2jbestkamo[j-1], lgth2, -1, 0, j, j ); // j-1, j
				copygaplencompactx( gaplen2jbest[j-1], gaplen2jbestkamo[j-1], lgth2, -1, 0, 1, 1 ); // half!




			}


//			extendgaplenpartly( gaplen1jbest[j-1], gaplen1, i, i ); // tmptmptmp
//			extendgaplenpartly( gaplen2jbest[j-1], gaplen2, 0, 0 ); // tmptmptmp

//			sfac = 0.0;


//			if( (g=*prept + fpenalty * sfac ) >= *mjpt )
			if( (g=*prept ) >= *mjpt )
			{
//				*mjpt = g - fpenalty * sfac;
				*mjpt = g;
				*mpjpt = i-1;


				freegaplenpartly( gaplen1jbestkamo[j-1], i-3, i-2 );
//				freegaplenpartly( gaplen2jbestkamo[j-1], j-3, j-2 );


//				addnewgaplen( gaplen1jbestkamo[j-1], gaplen1jprev[j-1], gaplen1, lgth1, -1, 0 );
//				addnewgaplen( gaplen2jbestkamo[j-1], gaplen2jprev[j-1], gaplen2, lgth2, -1, 0 );
//				reporterr( "copying gaplen1jbestkamo[%d-1] from galpen1jprev, j=%d, i=%d\n", j, j, i );
				copygaplencompactx( gaplen1jbestkamo[j-1], gaplen1jprev[j-1], lgth1, -1, 0, i, i ); // *mpjpt, i
//				copygaplenrestricted( gaplen2jbestkamo[j-1], gaplen2jprev[j-1], lgth2, -1, 0, j, j ); // j-1, j
//				copygaplencompactx( gaplen2jbestkamo[j-1], gaplen2jprev[j-1], lgth2, -1, 0, j, 1 ); // half!
//				reporterr( "copying gaplen2jbestkamo[%d-1] from galpen2jprev\n", j );
				copygaplencompactx( gaplen2jbestkamo[j-1], gaplen2jprev[j-1], lgth2-j, -1, 0, 1, 1 ); // ryouhou half!


//				if( j==2 && i==1 ) exit( 1 );



			}

//			extendgaplenpartly( gaplen1ibestkamo[i-1], gaplen1, 0, 0 ); // tmptmptmp
//			extendgaplenpartly( gaplen2ibestkamo[i-1], gaplen2, j, j ); // tmptmptmp


//			extendgaplenpartly( gaplen1jbestkamo[j-1], gaplen1, i, i ); // tmptmptmp
//			extendgaplenpartly( gaplen2jbestkamo[j-1], gaplen2, 0, 0 ); // tmptmptmp




//			pfactmp = calcpfac_gapex( gaplen2jbestkamo[j-1], gaplen1jbestkamo[j-1], j, i, i-*mpjpt, seq2[0], seq1[0], 0 ); // j-1 
			pfactmp = calcpfac_gapex_noidatend( gaplen2jbestkamo[j-1], gaplen1jbestkamo[j-1], 1, i, i-*mpjpt, seq2[0]+j, seq1[0], 0 ); // 2jbestkamo->half, 1jbestkamo->full
			pfac = pfactmp;
			m[j] += fpenalty * pfac;



			if( trywarp )
			{
				if( ( g=*prevwmrecordspt++ + fpenalty_shift ) > wm ) // naka ha osokute kamawanai
				{
//					fprintf( stderr, "WARP!!\n" );
					if( warpn && prevwarpi[j-1] == warpis[warpn-1] && prevwarpj[j-1] == warpjs[warpn-1] )
					{
						*ijppt = warpbase + warpn - 1;
					}
					else
					{
						*ijppt = warpbase + warpn;
						warpis = realloc( warpis, sizeof(int) * ( warpn+1 ) );
						warpjs = realloc( warpjs, sizeof(int) * ( warpn+1 ) );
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
					*warpipt  = *(warpipt-1);
					*warpjpt  = *(warpjpt-1);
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

			extendgaplencompactx( gaplen1jcurr[j], gaplen1, i );

			extendgaplencompactx( gaplen2jcurr[j], gaplen2+j, 0 );


			if( *ijppt < 0 )
			{
//				addnewgaplen( gaplen1jcurr[j], gaplen1jprev[j+*ijppt], gaplen1, lgth1, i, -*ijppt-1 );
//				addnewgaplen( gaplen2jcurr[j], gaplen2jprev[j+*ijppt], gaplen2, lgth2, -1, 0 );
//				reporterr( "copying gaplen1jcurr from gaplen1jbest, with a %d insertion\n", -*ijppt-1 ); 
				copygaplencompactx( gaplen1jcurr[j], gaplen1jprev[j+*ijppt], lgth1, i, -*ijppt-1, i, i ); // scope: i+*ijppt+1, i ?
//				reporterr( "copy end\n" ); 
//				copygaplenrestricted( gaplen2jcurr[j], gaplen2jprev[j+*ijppt], lgth2, -1, 0, j, j );
				copygaplencompactx( gaplen2jcurr[j], gaplen2jprev[j+*ijppt], lgth2, -1, 0, 0, -*ijppt ); // half! ryouho zureteru
			}
			else if( *ijppt > 0 )
			{
//				addnewgaplen( gaplen1jcurr[j], gaplen1jbest[j-1], gaplen1, lgth1, -1, 0 );
//				addnewgaplen( gaplen2jcurr[j], gaplen2jbest[j-1], gaplen2, lgth2, j, *ijppt-1 );
				copygaplencompactx( gaplen1jcurr[j], gaplen1jbest[j-1], lgth1, -1, 0, i, i );
//				copygaplenrestricted( gaplen2jcurr[j], gaplen2jbest[j-1], lgth2, j, *ijppt-1, j, j ); // j-*ijppt+1?
//				copygaplenrestricted_zurasu( gaplen2jcurr[j], gaplen2jbest[j-1], lgth2, 0, *ijppt-1, 0, 0, j, j ); // 2jcurr->half, but 2jbest->full, imanotokoro
				copygaplencompactx( gaplen2jcurr[j], gaplen2jbest[j-1], lgth2, 0, *ijppt-1, 0, 1 ); //ryouhou half

			}
			else
			{
//				addnewgaplen( gaplen1jcurr[j], gaplen1jprev[j-1], gaplen1, lgth1, -1, 0 );
//				addnewgaplen( gaplen2jcurr[j], gaplen2jprev[j-1], gaplen2, lgth2, -1, 0 );
				copygaplencompactx( gaplen1jcurr[j], gaplen1jprev[j-1], lgth1, -1, 0, i, i );
//				copygaplenrestricted( gaplen2jcurr[j], gaplen2jprev[j-1], lgth2, -1, 0, j, j );
				copygaplencompactx( gaplen2jcurr[j], gaplen2jprev[j-1], lgth2, -1, 0, 0, 1 ); // half
			}




			freegaplenpartly( gaplen1jcurr[j-1], i-3, i-2 ); // -1 dehanaku -2??
//			freegaplenpartly( gaplen2jcurr[j-1], j-3, j-2 ); // -1 dehanaku -2??
//			freegaplenpartly( gaplen2jcurr[j-1], j-3, j-2 ); // half!
			freegaplenpartly( gaplen1jbestkamo[j-1], i-3, i-2 ); // -1 dehanaku -2??
//			freegaplenpartly( gaplen2jbestkamo[j-1], j-3, j-2 ); // -1 dehanaku -2??
			freegaplenpartly( gaplen1jbest[j-1], i-3, i-2 ); // -1 dehanaku -2??
//			freegaplenpartly( gaplen2jbest[j-1], j-3, j-2 ); // -1 dehanaku -2??




			*curpt++ += wm;
			ijppt++;
			mjpt++;
			prept++;
			mpjpt++;
		}
		lastverticalw[i] = currentw[lgth2-1];

//		freegaplenpartly( gaplen1icurr[i-1], i-1, i-1 );
		freegaplenpartly( gaplen1icurr[i-1], 0, lgth1-i );
		freegaplenpartly( gaplen2icurr[i-1], 0, lgth2 );
//		freegaplenpartly( gaplen1ibestkamo[i-1], i-1, i-1 );
		freegaplenpartly( gaplen1ibestkamo[i-1], 0, lgth1-i );
		freegaplenpartly( gaplen2ibestkamo[i-1], 0, lgth2 );

		if( trywarp )
		{
			fltncpy( prevwmrecords, wmrecords, lastj );
			intncpy( prevwarpi, warpi, lastj );
			intncpy( prevwarpj, warpj, lastj );
		}
//if( i == 2 ) exit( 1 );
	}

	if( trywarp )
	{
//		fprintf( stderr, "wm = %f\n", wm );
//		fprintf( stderr, "warpn = %d\n", warpn );
		free( wmrecords );
		free( prevwmrecords );
		free( warpi );
		free( warpj );
		free( prevwarpi );
		free( prevwarpj );
	}


		
	/*
	fprintf( stderr, "\n" );
	for( i=0; i<icyc; i++ ) fprintf( stderr,"%s\n", seq1[i] );
	fprintf( stderr, "#####\n" );
	for( j=0; j<jcyc; j++ ) fprintf( stderr,"%s\n", seq2[j] );
	fprintf( stderr, "====>" );
	for( i=0; i<icyc; i++ ) strcpy( mseq1[i], seq1[i] );
	for( j=0; j<jcyc; j++ ) strcpy( mseq2[j], seq2[j] );
	*/
	if( constraint )
	{
		Atracking_localhom( impmatch, currentw, lastverticalw, seq1, seq2, mseq1, mseq2, ijp, icyc, jcyc, warpis, warpjs, warpbase );
	}
	else
		Atracking( currentw, lastverticalw, seq1, seq2, mseq1, mseq2, ijp, icyc, jcyc, tailgp, warpis, warpjs, warpbase );

	if( warpis ) free( warpis );
	if( warpjs ) free( warpjs );

//	fprintf( stderr, "### impmatch = %f\n", *impmatch );

	resultlen = strlen( mseq1[0] );
	if( alloclen < resultlen || resultlen > N )
	{
		fprintf( stderr, "alloclen=%d, resultlen=%d, N=%d\n", alloclen, resultlen, N );
		ErrorExit( "LENGTH OVER!\n" );
	}


	for( i=0; i<icyc; i++ ) strcpy( seq1[i], mseq1[i] );
	for( j=0; j<jcyc; j++ ) strcpy( seq2[j], mseq2[j] );

//	reporterr( "clearing\n" );
	cleargaplens( gaplens );
	if( masklist1 ) FreeIntMtx( masklist1 ); masklist1 = NULL;
	if( masklist2 ) FreeIntMtx( masklist2 ); masklist2 = NULL;
	if( nmask ) free( nmask ); nmask = NULL;



/* maikai free */


	fprintf( stderr, "wm = %f\n", wm - *impmatch);
	fprintf( stderr, "*impmatch = %f\n", *impmatch);

	int kenzan = 0;
	for( i=0; i<icyc; i++ ) for( j=0; j<jcyc; j++ )
	{
		kenzan += pairgapcount( mseq1[i], mseq2[j] );
	}


	reporterr( "kenzan = %d -> %f\n", kenzan, (double)kenzan /( icyc*jcyc ) );

	double pairscore, nogappairscore, diff;
	char **pseq;
	pseq = AllocateCharMtx( 2, strlen( seq1[0] ) + 1 );
	pairscore = nogappairscore = 0.0;
	for( i=0; i<icyc; i++ ) for( j=0; j<jcyc; j++ )
	{
		strcpy( pseq[0], seq1[i] );
		strcpy( pseq[1], seq2[j] );
		commongappick( 2, pseq );
		c = which[i][j];
		pairscore += eff1[i] * eff2[j] * naivepairscore11_dynmtx( matrices[c], pseq[0], pseq[1], penalty );
		nogappairscore += eff1[i] * eff2[j] * naivepairscore11_dynmtx( matrices[c], pseq[0], pseq[1], 0 );
	}

	FreeCharMtx( pseq );
	diff = (pairscore - wm + *impmatch ) / (double)strlen( seq1[0] );
	reporterr( "pairscore = %f\n", (double)pairscore );
	reporterr( "pairscore-nogappairscore = %f\n", (double)(pairscore-nogappairscore) );
	reporterr( "pairscore-nogappairscore / penalty = %f\n", (double)(pairscore-nogappairscore)/(double)(fpenalty) );
	reporterr( "diff = %f\n\n", diff );

	if( ( !trywarp && fabs( diff ) > 0.01 ) || PFACERROR )
//	if( abs( pairscore - wm +*impmatch ) > 0.01 )
//	if( abs( pairscore - wm +*impmatch ) > 0.01 )
	{
		for( i=0; i<icyc; i++ )
			printf( ">group1\n%s\n", seq1[i] );
		for( j=0; j<jcyc; j++ )
			printf( ">group2\n%s\n", seq2[j] );
		exit( 1 );
	}



	return( wm );
}
